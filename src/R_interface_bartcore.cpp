#include "config.hpp"
#include "R_interface_bartcore.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <initializer_list>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <external/Rinternals.h>
#include <R_ext/Random.h> // GetRNGstate, PutRNGstate
#include <R_ext/Utils.h>  // R_CheckUserInterrupt

#include <external/random.h>
#include <external/stats.h> // ext_quantileOfChiSquared and its inverse

#include <rc/bounds.h>
#include <rc/util.h>

#include "bartcore/bartcore.hpp"

#include "R_interface_bartcore_common.hpp"
#include "R_interface_fitCallback.hpp"

using std::size_t;
using std::uint32_t;
using bartcore_bridge::adoptVector;
using bartcore_bridge::augmentationDistribution;
using bartcore_bridge::AugmentationDistribution;
using bartcore_bridge::AugmentationInputs;
using bartcore_bridge::BartcoreHolder;
using bartcore_bridge::callRaisingExceptions;
using bartcore_bridge::captureExceptions;
using bartcore_bridge::computeWorkingResponse;
using bartcore_bridge::distributionDrawsPrecision;
using bartcore_bridge::drawAugmentation;
using bartcore_bridge::enforceBinaryWeightPolicy;
using bartcore_bridge::refuseBinaryWeightChange;
using bartcore_bridge::refuseBinomialResponseSwap;
using bartcore_bridge::refuseCscReferenceAgainstStore;
using bartcore_bridge::refuseEmptyTreeStore;
using bartcore_bridge::refuseMultiForestMutation;
using bartcore_bridge::refuseMultiForestResponseMutation;
using bartcore_bridge::refuseMultiForestWarmStart;
using bartcore_bridge::refuseNonBinaryMask;
using bartcore_bridge::refuseNonFinite;
using bartcore_bridge::refusePinnedSigmaChange;
using bartcore_bridge::refuseChainOffsetRederivation;
using bartcore_bridge::refuseSavedGPDrawReanchor;
using bartcore_bridge::refuseSparseLeafCovariate;
using bartcore_bridge::refuseUndefinedTestFits;
using bartcore_bridge::ResponseConduit;
using bartcore_bridge::runHolder;
using bartcore_bridge::supportFamily;
using bartcore_bridge::validateColumnValues;
using bartcore_bridge::validateResponseSupport;
using bartcore_bridge::validateTestContainerAgainstStore;

namespace {

// The external pointer's protection slot holds exactly the R vectors the
// engine keeps pointers into (pinBorrowedSlices below): a CSC build's store
// keeps each column's slice of the dgCMatrix's @i and @x until the column is
// first mutated, so those two vectors are held there until every CSC column
// owns its values (releaseOwnedSlices), and a dense build, which keeps no
// pointer into R memory, holds nothing. Every other value the engine keeps
// lives in a holder-owned buffer (adoptVector below) or in the store's owned
// codes. The data object itself is not held: the sampler's data field keeps
// it, a saved pointer then writing at most a sparse build's two vectors.
enum {
  PROT_BORROWED = 0,
  PROT_COUNT
};

// Refusal shared by every storage = "single" gate: fp32 residual storage is
// v1-scoped to the gaussian constant-leaf path.
static const char storageSingleUnsupportedMessage[] =
  "storage = \"single\" is currently supported only for gaussian models "
  "with constant leaves";

// Tolerance for a user-supplied probability vector that must sum to 1.0:
// sqrt(DBL_EPSILON) = 2^-26 = 1.4901161193847656e-08, which R's all.equal,
// tinytest::expect_equal and testthat all default to when asked whether two
// numbers are the same; shares combiner.hpp's zeroMultiplierTolerance
// derivation. Written as a hex literal because 2^-26 is exact.
static constexpr double sumToOneTolerance = 0x1p-26;

// Holds in the pointer's protection slot the @i and @x of the dgCMatrix a
// train build over \p dataExpr reads its CSC columns from - the data's x
// itself, or a mixed container's sparse part - as the vectors themselves, so
// that R neither frees nor modifies them in place while the store points into
// them. A data object with no sparse part leaves the slot empty.
void pinBorrowedSlices(SEXP ptrExpr, SEXP dataExpr) {
  SEXP xExpr = PROTECT(Rf_getAttrib(dataExpr, Rf_install("x")));
  SEXP sparseExpr = R_NilValue;
  if (Rf_inherits(xExpr, "dgCMatrix"))
    sparseExpr = xExpr;
  else if (Rf_inherits(xExpr, "dbartsMixedMatrix"))
    sparseExpr = rc_getListElement(xExpr, "sparse");
  PROTECT(sparseExpr);
  if (!Rf_inherits(sparseExpr, "dgCMatrix")) {
    UNPROTECT(2);
    return;
  }
  SEXP rowsExpr = PROTECT(Rf_getAttrib(sparseExpr, Rf_install("i")));
  SEXP valuesExpr = PROTECT(Rf_getAttrib(sparseExpr, Rf_install("x")));
  SEXP slicesExpr = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(slicesExpr, 0, rowsExpr);
  SET_VECTOR_ELT(slicesExpr, 1, valuesExpr);
  SET_VECTOR_ELT(R_ExternalPtrProtected(ptrExpr), PROT_BORROWED, slicesExpr);
  UNPROTECT(5);
}

// Empties the slot pinBorrowedSlices fills once every CSC-backed column of
// \p data holds its values in owned buffers. Called when a mutation call
// returns: a column's first update moves its values there, its transaction's
// rollback finishing inside the call, and nothing later returns a column to
// its borrowed slice, so the store then points into no R memory.
void releaseOwnedSlices(SEXP ptrExpr, const bartcore::ColumnStore& data) {
  SEXP protExpr = R_ExternalPtrProtected(ptrExpr);
  if (VECTOR_ELT(protExpr, PROT_BORROWED) == R_NilValue) return;
  for (size_t j = 0; j < data.numPredictors; ++j)
    if (data.columnIsCscBacked(j) && data.cscColumnOwned[j] == 0) return;
  SET_VECTOR_ELT(protExpr, PROT_BORROWED, R_NilValue);
}

void holderFinalizer(SEXP ptrExpr) {
  BartcoreHolder* holder =
    static_cast<BartcoreHolder*>(R_ExternalPtrAddr(ptrExpr));
  if (holder == NULL) return;
  delete holder;
  R_ClearExternalPtr(ptrExpr);
}

// The bartcore_create* entry points share this holder-installation boilerplate:
// register the finalizer on a null-address external pointer first
// (R_SetExternalPtrAddr does not allocate, so no OOM longjmp can strand the
// holder between its construction and its finalizer), build the holder, then
// install its address. \p buildHolder returns the holder; its own parse errors
// longjmp past this before any address is installed. The protection vector
// holds what the build borrows from dataExpr (PROT_BORROWED).
template <typename BuildHolder>
SEXP createExternalHolder(SEXP dataExpr, BuildHolder buildHolder) {
  SEXP protExpr = PROTECT(Rf_allocVector(VECSXP, PROT_COUNT));
  SEXP result = PROTECT(R_MakeExternalPtr(NULL, R_NilValue, protExpr));
  pinBorrowedSlices(result, dataExpr);
  R_RegisterCFinalizerEx(result, holderFinalizer, static_cast<Rboolean>(FALSE));

  BartcoreHolder* holder = buildHolder();
  R_SetExternalPtrAddr(result, holder);

  UNPROTECT(2);
  return result;
}

BartcoreHolder& holderFromExpression(SEXP ptrExpr) {
  BartcoreHolder* holder =
    static_cast<BartcoreHolder*>(R_ExternalPtrAddr(ptrExpr));
  if (holder == NULL)
    Rf_error("bartcore function called on NULL external pointer");
  // dbarts_sampler_destroy releases the engine behind a live holder, so a
  // non-null address is not by itself a live sampler; the R5 object reaches
  // that state through its own dead-pointer branch (bartcore_isValidPointer)
  // rather than here, and every method that skips the branch says so
  if (holder->sampler == NULL)
    Rf_error("bartcore function called on a destroyed sampler");
  return *holder;
}

} // namespace

namespace bartcore_bridge {

// COPY-ON-SET, both surfaces': the engine borrows a value vector for the
// sampler's lifetime, so what it borrows is a holder-owned buffer rather than
// an R vector or a flat caller's array. Every creation route a flat C handle
// can name sizes each buffer to the sampler's own counts, so a set there is a
// copy into storage that already exists; the resize is what the two R conduits
// that move a count (bartcore_setData, bartcore_setTestPredictor) go through,
// and what covers bartcore_createFromHandle, which sizes ownedResponse alone
// and whose holder no handle can name. It is the only allocation any set
// performs. A null \c values installs nothing, which is the removal the offset
// conduits admit.
const double* adoptVector(std::vector<double>& owned, const double* values,
                          std::size_t count) {
  if (values == NULL) return NULL;
  if (owned.size() != count) owned.resize(count);
  std::memcpy(owned.data(), values, count * sizeof(double));
  return owned.data();
}

SEXP readNullableSlot(SEXP objectExpr, const char* name);

} // namespace bartcore_bridge

namespace {

// validates a column-major matrix of predictors against the store: matching
// column count and representable categorical codes; returns the row count
size_t validatePredictorMatrix(const bartcore::SamplerBase& sampler,
                               SEXP xExpr, const char* caller) {
  size_t numPredictors = sampler.shape().numPredictors;
  SEXP dims = Rf_getAttrib(xExpr, R_DimSymbol);
  if (!Rf_isReal(xExpr) || Rf_isNull(dims) || Rf_xlength(dims) != 2 ||
      static_cast<size_t>(INTEGER(dims)[1]) != numPredictors)
    Rf_error("%s: requires a numeric matrix with matching columns", caller);
  size_t numRows = static_cast<size_t>(INTEGER(dims)[0]);
  for (size_t j = 0; j < numPredictors; ++j)
    validateColumnValues(sampler.data(), j, REAL(xExpr) + j * numRows,
                         numRows);
  return numRows;
}

// The subset of the R specification objects (dbartsControl, dbartsData,
// dbartsModel) the engine consumes. Pointers borrow from the expressions;
// error paths may leak the parse vectors - Rf_error longjmps past
// destructors, so the leak is deliberate and bounded by the R error.

struct ParsedControl {
  bool verbose = false;
  bool keepTrainingFits = true;
  // the level-fiber Gibbs step (control@levelGibbs, a tri-state logical: NA
  // is the automatic mode), the mode every forest is built with; a change
  // reaches the forests through the move install (resolveMoveSettings), never
  // through bartcore_setControl
  bartcore::LevelGibbsMode levelGibbs = bartcore::LevelGibbsMode::automatic;
  // the binary families' step rescaling the leaves and k together
  // (control@rescaleTrees); bartcore_setControl pushes a change
  bool rescaleTrees = true;
  bool keepTrees = false;
  // SamplerOptions::freshLatentsAfterChange; bartcore_setControl pushes it
  bool freshLatentsAfterChange = true;
  // opt-in fp32 running residual (control@storage == "single"); the
  // createSampler gate refuses it for anything but a gaussian constant-leaf
  // model
  bool fp32Residual = false;
  size_t defaultNumSamples = 0;
  size_t numChains = 1;
  size_t numThreads = 1;
  uint32_t treeThinningRate = 1;
  uint32_t printEvery = 100;
  uint32_t printCutoffs = 0;
  // the four engine limits the control exposes; creation-time, so
  // bartcore_setControl never pushes them
  size_t categoricalExhaustiveCap = bartcore::categoricalExhaustiveCap;
  size_t testFitParallelCutoff = 65536;
  size_t predictParallelCutoff = 0;
  double sparseDensityThreshold = bartcore::sparseDensityThreshold;
  bool haveRngSeed = false;
  std::uint_least32_t rngSeed = 0;
};

// Parsed outputs of an R-side mixed test container (a dbartsMixedMatrix as
// x.test). denseAssembly and the index vectors are owned here (the test store
// copies them at build, so they need only outlive the ensuing build call);
// the CSC pointers borrow the container's sparse part, valid while it stays
// protected. Held by value in ParsedData and in the mutation entry points'
// unwind-protected scopes, so an error jump destroys it and frees its buffers.
struct ParsedTestContainer {
  std::vector<double> denseAssembly;
  // the code channel beside it, filled only for a consumer that reads the
  // view a column at a time: the dense FACTOR columns as int32 level codes,
  // with denseChannels saying which channel each predictor's slice sits in.
  // Both empty - and the channel unpublished - for a block-addressed consumer
  // such as the test-store build.
  std::vector<std::int32_t> codeAssembly;
  std::vector<std::int32_t> denseChannels;
  std::vector<std::int32_t> columnSources;
  std::vector<bartcore::xint_t> cscReferenceCodes;
  // the borrowed view the test build takes, over the buffers above and the
  // container's sparse part; published once each is final
  bartcore::PredictorSource view;
};

// A sparse mutation argument's parsed storage: the borrowed view the engine
// reads column by column, the buffers it points into, and the store types of
// the columns it names. Its sparse columns stay the argument's own slots,
// never expanded; its dense columns are copied as doubles. Held by value in
// the entrance's unwindProtect frame, so the validation jump frees it.
struct ParsedMutationSource {
  std::vector<double> denseAssembly;
  std::vector<std::int32_t> columnSources;
  std::vector<bartcore::xint_t> referenceCodes;
  std::vector<bartcore::ColumnKind> storeTypes;
  // the argument's per-sparse-column reference metadata, borrowed from the
  // container; NULL for a bare dgCMatrix, whose implicit rows are the zero its
  // own storage means
  const int* referenceMeta = NULL;
  const int* categoryCountMeta = NULL;
  size_t numSparseColumns = 0;
  bartcore::PredictorSource view;
};

struct ParsedData {
  const double* y = NULL;
  size_t numObservations = 0;
  size_t numPredictors = 0;
  std::vector<bartcore::ColumnKind> columnTypes;
  bool anyCategorical = false;
  // any column the store must be told about: the typing channel is published
  // on this, not on anyCategorical, so an ordered factor with no unordered
  // factor beside it still reaches the store as its own kind
  bool anyFactor = false;
  // The borrowed view every training entrance reads: a plain matrix and the
  // dense columnar container leave it unmapped over denseAssembly or the R
  // matrix, while a dgCMatrix and the mixed container map each column onto the
  // CSC triple (negative) or the dense block (nonnegative). Published field by
  // field below, as each owning buffer becomes final.
  bartcore::PredictorSource predictors;
  // the storage FLAVOR the parse saw, kept for the refusal texts and the
  // CSC code-validation memory-safety gates that must not key on the map
  bool xIsSparse = false;
  bool xIsMixed = false;
  std::vector<std::int32_t> columnSources;
  // per sparse column of a mixed container: the reference level's 0-based
  // code and the level count K, borrowed from the container (null unless it
  // carries a sparse block, whose metadata the parse validates). Resolved per
  // predictor into cscReferenceCodes / categoryCounts once varTypes marks the
  // CSC-backed categorical columns.
  const int* cscReferenceMeta = NULL;
  const int* cscCategoryCountMeta = NULL;
  size_t numSparseColumns = 0;
  // per predictor, the level count its host declares (0 = infer from the
  // codes): a CSC-backed categorical column's from the container metadata
  // above, a dense-backed one's from the attr(x, "factor.levels") table the
  // model-matrix builders attach. Empty when nothing declares one.
  std::vector<std::uint32_t> categoryCounts;
  std::vector<bartcore::xint_t> cscReferenceCodes;
  // a columnar container's transiently assembled dense block (the view's
  // denseValues either flavor); owned here so it lives exactly as long as the
  // parse result, which is all either build needs - an unmapped build
  // quantizes into owned codes and a mapped one copies the block
  std::vector<double> denseAssembly;
  // the code channel beside it: a dense container's FACTOR columns as int32
  // level codes, packed over the columns that take them, with denseChannels
  // saying which channel each predictor's slice sits in. Empty - and the
  // channel unpublished - when no dense column is a factor, which leaves the
  // view the single block every entrance took before.
  std::vector<std::int32_t> codeAssembly;
  std::vector<std::int32_t> denseChannels;
  // the test view, unmapped over the x.test matrix or filled from the parsed
  // container below; the test store copies its raw either way
  bartcore::PredictorSource testPredictors;
  size_t numTestObservations = 0;
  bool testIsMixed = false;
  ParsedTestContainer testContainer;
  const double* weights = NULL;
  const double* offset = NULL;
  const double* testOffset = NULL;
  // a binomial (logistic) response, read off the data object's counts slot:
  // the successes, which y then points at, and the trials; empty for every
  // other response (parseBinomialCounts)
  std::vector<double> binomialSuccesses, binomialTrials;
  // the per-forest amplitude bases a multi-forest fit's amplitudes
  // multiply, EMPTY for every single-forest model. Entry f is forest f's
  // n x basisColumns[f] matrix as R holds it - COLUMN-major -
  // borrowed from the data object and transposed into the engine's row-major
  // contract at the build; a null entry leaves forest f the dense all-ones
  // column the engine synthesizes.
  std::vector<const double*> bases;
  std::vector<size_t> basisColumns;
  // what each forest multiplies, read from the data object as R's
  // forestBasisKind reads it: none where the basis is null, levels where the
  // object records levels for it, numbers otherwise
  std::vector<bartcore::ForestKind> basisKinds;
  // each forest's entry of the data object's record of a numeric column's
  // scale, R_NilValue where it records none; borrowed from the object and
  // checked only where it is handed on (applyForestBases)
  std::vector<SEXP> basisScales;
  double sigmaEstimate = 1.0;
  std::vector<uint32_t> maxNumCuts;
  // whether a grid that is derived is taken at the predictor's quantiles:
  // the data object's useQuantiles, NA (stated by none) reading as uniform
  bool useQuantiles = false;
  // the data object's record of the columns its sampler has seen missing, a
  // byte per predictor; empty where it carries none. Read at creation only: a
  // setData takes the sampler's flags, not its argument's.
  std::vector<std::uint8_t> missingSeen;
  // the cut grids and weights the data object records for its sampler, one
  // entry per predictor, empty where the column derives its own; both empty
  // where it records none. Read at creation only, never by a data handle.
  std::vector<std::vector<double>> suppliedCutPoints;
  std::vector<std::vector<double>> suppliedCutMass;
  // the calibration map's anchor and unit the data object records, NaN where
  // it records none
  double forestAnchor = std::numeric_limits<double>::quiet_NaN();
  double forestUnit = std::numeric_limits<double>::quiet_NaN();
  // the leaf standardization the data object records for the forest of
  // linear or gp leaves, a center and a scale per covariate (the scale NaN
  // for a column without spread) and a gp leaf's lengthscales; empty where
  // it records none. Read at creation only, never by a data handle.
  std::vector<double> suppliedLeafCenters, suppliedLeafScales,
    suppliedLeafLengthscales;
};

struct ParsedModel {
  double birthOrDeathProbability = 0.6;
  double swapProbability = 0.0;
  double changeProbability = 0.4;
  double perturbProbability = 0.0;
  int32_t perturbWidth = bartcore::perturbWidth;
  double ruleGibbsProbability = 0.0;
  double birthProbability = 0.5;
  double nodeScale = 0.5;
  // the leaf prior's named sd in response units, NA when the prior is
  // written with k: the model's prior.scale slot over its fixed k or its chi
  // scale, the pair the R surface encodes a named sd as. Finite, the
  // single-forest engine states it as k against the data's scale; the
  // two-forest and multinomial creation paths refuse it by name below.
  double namedSd = NA_REAL;
  double power = 2.0;
  double base = 0.95;
  const double* splitProbabilities = NULL;
  bool updateK = false;
  double k = 2.0;
  double kDf = 1.5;
  double kScale = HUGE_VAL;
  bool sigmaIsFixed = false;
  double fixedSigmaSq = 1.0; // the residual variance fixed() holds
  double sigmaDf = 3.0;
  double sigmaQuantile = 0.9;
  // the chi-squared prior's scale before anchoring to the sigma estimate
  double sigmaRawScale = 1.0;
  // Student-t residual degrees of freedom: NaN is the Gaussian default, a
  // positive value fixes nu, 0 estimates it on the grid. The dbarts()/bart2
  // surface attaches it (the model's resid.df attribute); absent it stays
  // NaN.
  double residualDf = NA_REAL;
  // per-predictor monotone directions in {-1, 0, +1}, narrowed from the R
  // integer spec; empty when no constraint is declared
  std::vector<std::int8_t> monotoneDirections;
  // the monotone prior, 0 "leaf" or 1 "joint" (bartcore::MonotonePrior);
  // read only with directions
  std::uint8_t monotonePrior = 0;
  // the single forest's split-variable restriction: the 0-based columns it
  // may split on, narrowed from the model's resolved 1-based forest.columns;
  // empty leaves every column available
  std::vector<size_t> forestColumns;
  // per-forest interaction constraint: interactionMaxOrder caps the
  // distinct split variables on any path (0 = uncapped);
  // interactionForbiddenPairs is a flat 0-based (a, b) stream (two indices
  // per forbidden co-occurrence). Both defaults leave the path free.
  size_t interactionMaxOrder = 0;
  std::vector<size_t> interactionForbiddenPairs;
  // per-forest block-additive constraint (per-tree column grouping): blockOfColumn is the 0-based
  // group index per predictor (negative = in no block), blockTreeCounts the
  // per-group tree capacity summing to numTrees. Empty leaves every tree
  // unrestricted, byte-for-byte the default path.
  std::vector<std::int32_t> blockOfColumn;
  std::vector<size_t> blockTreeCounts;
  // a linear or gp leaf prior's designated covariate columns (0-based);
  // empty for the constant leaf
  std::vector<size_t> leafCovariateColumns;
  // gp leaf priors only: selects the function-valued leaf model over the
  // linear one; lengthscales empty for the median-distance heuristic
  bool gpLeaves = false;
  std::vector<double> gpLengthscales;
  size_t gpMaxLeafSize = 256;
  // the first mean forest's tree count, from the model's first forest record
  size_t numTrees = 75;
  // whether the family is one of the binary latent families, probit or
  // logistic, which the creation's family name says
  bool responseIsBinary = false;
  // ordinal (cumulative-probit) response shape: the ordered category count
  // K the model records, the third response shape beside the binary and
  // continuous ones. K >= 2 selects the ordinal family; 0 (NA on the model) is
  // a non-ordinal response.
  size_t numOrdinalCategories = 0;
  // negative-binomial count response shape: the fourth response shape beside
  // the binary, ordinal, and continuous ones, marked by the model's shape
  // setting; shape is the r spec, the residualDf sign convention - a positive
  // value fixes r there (an integer), a non-positive value estimates r on the
  // grid. NA on the model leaves a non-count response.
  bool countResponse = false;
  double shape = NA_REAL;
  // how the weights are read, from the model's resolved weights.type:
  // "frequency" reads them as counts of identical rows, anything else as
  // precisions
  bartcore::WeightsReading weightsReading = bartcore::WeightsReading::precision;
};

/// A slot of an S4 object, with the marker R stores for a slot holding NULL
/// read as R_NilValue. The result is borrowed from \p object.
SEXP slotOrNull(SEXP object, const char* name) {
  SEXP value = Rf_getAttrib(object, Rf_install(name));
  return rc_isS4Null(value) ? R_NilValue : value;
}

// Slot temporaries feed rc_ validators and further attribute reads, both of
// which can allocate; reprotecting each read keeps the temporary live over
// its use window without per-site protection stack churn.
#define REPROTECT_SLOT(target, parent, name, index) \
  REPROTECT((target) = Rf_getAttrib((parent), Rf_install(name)), (index))

/// Runs \p body and frees what it captures by value however the body ends.
///
/// An R error longjmps past C++ destructors, so an owner (a std::vector, a
/// std::string, a std::unique_ptr, a struct holding one) live in any frame the
/// jump crosses leaks. The closure is moved to the heap and R_UnwindProtect
/// deletes it on the normal return and on the jump alike, so its by-value
/// captures are freed either way.
///
/// Nothing else is protected. A local declared in the body lives in the body's
/// own frame and leaks on the jump, as does a local of the caller, which the
/// jump crosses too. An owner that is live across a call that can raise
/// (Rf_error, an rc_ validator, GetRNGstate, an R allocation, a helper that
/// calls one) is therefore an init-capture, default-constructed and filled in
/// the body, or it leaves scope before that call. A capture must own nothing
/// when the closure is built, which is in the caller and before the
/// continuation's allocation, itself able to longjmp; the moved-from \p body
/// left in this frame is crossed by the jump too and owns nothing only because
/// the move leaves it empty. Raising a captured
/// message, Rf_error("%s", s.c_str()), is safe: R copies the message before it
/// jumps, and the closure is deleted on the way out.
///
/// The body runs under callRaisingExceptions: R_UnwindProtect is a C frame, so
/// a C++ exception may not pass it, and the entry's own guard sits above it.
/// An exception escaping the body therefore unwinds the body's frames, its
/// locals freed, and is raised as an R error inside the protected call, which
/// deletes the closure like any other jump.
template <typename Body>
SEXP unwindProtect(Body body) {
  // allocate the continuation before the heap copy: R_MakeUnwindCont can
  // longjmp on OOM, and a copy made first would leak past that jump
  SEXP continuation = PROTECT(R_MakeUnwindCont());
  Body* held = new Body(std::move(body));
  SEXP result = R_UnwindProtect(
    [](void* p) -> SEXP {
      return callRaisingExceptions(*static_cast<Body*>(p));
    }, held,
    [](void* p, Rboolean) { delete static_cast<Body*>(p); }, held,
    continuation);
  UNPROTECT(1);
  return result;
}

// Attach \p value under the attribute named \p name. Interning a name the
// process has not seen allocates, and C++ leaves the evaluation order of a
// call's arguments unspecified, so a freshly allocated value passed as a
// sibling argument of Rf_install could be collected before it is attached;
// rooting it here orders the two.
void setAttribByName(SEXP target, const char* name, SEXP value) {
  PROTECT(value);
  Rf_setAttrib(target, Rf_install(name), value);
  UNPROTECT(1);
}

/// A level-step mode, the tri-state logical the control's slot and a
/// forest's own entry hold: NA is automatic. NA is a value here and not a
/// refusal, so the logical is read raw rather than through rc_getBool, which
/// narrows to bool and would read NA as true.
bartcore::LevelGibbsMode parseLevelGibbs(SEXP modeExpr) {
  rc_assertBoolConstraints(modeExpr, "level gibbs", RC_LENGTH | RC_EQ,
                           rc_asRLength(1), RC_NA | RC_YES, RC_END);
  int value = LOGICAL(modeExpr)[0];
  return value == NA_LOGICAL
    ? bartcore::LevelGibbsMode::automatic
    : (value != 0 ? bartcore::LevelGibbsMode::on
                  : bartcore::LevelGibbsMode::off);
}

void parseControl(ParsedControl& control, SEXP controlExpr) {
  SEXP slotExpr;
  PROTECT_INDEX slotIndex;
  PROTECT_WITH_INDEX(R_NilValue, &slotIndex);

  REPROTECT_SLOT(slotExpr, controlExpr, "verbose", slotIndex);
  control.verbose = rc_getBool(slotExpr, "verbose", RC_LENGTH | RC_GEQ,
                               rc_asRLength(1), RC_END);

  REPROTECT_SLOT(slotExpr, controlExpr, "keepTrainingFits", slotIndex);
  control.keepTrainingFits =
    rc_getBool(slotExpr, "keep training fits", RC_LENGTH | RC_EQ,
               rc_asRLength(1), RC_END);

  REPROTECT_SLOT(slotExpr, controlExpr, "levelGibbs", slotIndex);
  control.levelGibbs = parseLevelGibbs(slotExpr);

  REPROTECT_SLOT(slotExpr, controlExpr, "rescaleTrees", slotIndex);
  control.rescaleTrees = rc_getBool(slotExpr, "rescale trees",
                                    RC_LENGTH | RC_EQ, rc_asRLength(1),
                                    RC_END);
  REPROTECT_SLOT(slotExpr, controlExpr, "freshLatentsAfterChange", slotIndex);
  control.freshLatentsAfterChange =
    rc_getBool(slotExpr, "fresh latents after change", RC_LENGTH | RC_EQ,
               rc_asRLength(1), RC_NA | RC_NO, RC_END);

  REPROTECT_SLOT(slotExpr, controlExpr, "categoricalExhaustiveCap", slotIndex);
  control.categoricalExhaustiveCap = static_cast<size_t>(
    rc_getInt(slotExpr, "categorical exhaustive cap", RC_LENGTH | RC_EQ,
              rc_asRLength(1), RC_VALUE | RC_GEQ, 2, RC_VALUE | RC_LEQ, 30,
              RC_END));

  REPROTECT_SLOT(slotExpr, controlExpr, "testFitParallelCutoff", slotIndex);
  control.testFitParallelCutoff = static_cast<size_t>(
    rc_getInt(slotExpr, "test fit parallel cutoff", RC_LENGTH | RC_EQ,
              rc_asRLength(1), RC_VALUE | RC_GEQ, 1, RC_END));

  REPROTECT_SLOT(slotExpr, controlExpr, "predictParallelCutoff", slotIndex);
  control.predictParallelCutoff = static_cast<size_t>(
    rc_getInt(slotExpr, "predict parallel cutoff", RC_LENGTH | RC_EQ,
              rc_asRLength(1), RC_VALUE | RC_GEQ, 1, RC_END));

  REPROTECT_SLOT(slotExpr, controlExpr, "sparseDensityThreshold", slotIndex);
  control.sparseDensityThreshold =
    rc_getDouble(slotExpr, "sparse density threshold", RC_LENGTH | RC_EQ,
                 rc_asRLength(1), RC_VALUE | RC_GEQ, 0.0, RC_VALUE | RC_LEQ,
                 1.0, RC_END);

  REPROTECT_SLOT(slotExpr, controlExpr, "keepTrees", slotIndex);
  control.keepTrees = rc_getBool(slotExpr, "keep trees", RC_LENGTH | RC_EQ,
                                 rc_asRLength(1), RC_END);

  // storage precision: "single" opts the running residual into fp32; anything
  // else (default "double", or an old control lacking the slot) keeps the
  // fp64 engine
  REPROTECT_SLOT(slotExpr, controlExpr, "storage", slotIndex);
  control.fp32Residual =
    Rf_isString(slotExpr) && rc_getLength(slotExpr) >= 1 &&
    STRING_ELT(slotExpr, 0) != NA_STRING &&
    std::strcmp(CHAR(STRING_ELT(slotExpr, 0)), "single") == 0;

  REPROTECT_SLOT(slotExpr, controlExpr, "n.samples", slotIndex);
  control.defaultNumSamples = static_cast<size_t>(
    rc_getInt(slotExpr, "number of samples", RC_LENGTH | RC_EQ,
              rc_asRLength(1), RC_VALUE | RC_GEQ, 0, RC_END));

  REPROTECT_SLOT(slotExpr, controlExpr, "n.chains", slotIndex);
  control.numChains = static_cast<size_t>(
    rc_getInt(slotExpr, "number of chains", RC_LENGTH | RC_EQ,
              rc_asRLength(1), RC_VALUE | RC_GEQ, 1, RC_END));

  REPROTECT_SLOT(slotExpr, controlExpr, "n.threads", slotIndex);
  control.numThreads = static_cast<size_t>(
    rc_getInt(slotExpr, "number of threads", RC_LENGTH | RC_EQ,
              rc_asRLength(1), RC_VALUE | RC_GEQ, 1, RC_END));

  REPROTECT_SLOT(slotExpr, controlExpr, "n.thin", slotIndex);
  control.treeThinningRate = static_cast<uint32_t>(
    rc_getInt(slotExpr, "tree thinning rate", RC_LENGTH | RC_EQ,
              rc_asRLength(1), RC_VALUE | RC_GEQ, 0, RC_END));

  REPROTECT_SLOT(slotExpr, controlExpr, "printEvery", slotIndex);
  int printValue = rc_getInt(slotExpr, "print every", RC_LENGTH | RC_EQ,
                             rc_asRLength(1), RC_VALUE | RC_GEQ, 1,
                             RC_NA | RC_YES, RC_END);
  if (printValue != NA_INTEGER)
    control.printEvery = static_cast<uint32_t>(printValue);

  REPROTECT_SLOT(slotExpr, controlExpr, "printCutoffs", slotIndex);
  printValue = rc_getInt(slotExpr, "print cutoffs", RC_LENGTH | RC_EQ,
                         rc_asRLength(1), RC_VALUE | RC_GEQ, 0, RC_NA | RC_YES,
                         RC_END);
  if (printValue == NA_INTEGER) printValue = 0;
  control.printCutoffs = static_cast<uint32_t>(printValue);

  // rngKind and rngNormalKind are not consumed by this engine; the R side
  // refuses them before creation, so they are not read here
  REPROTECT_SLOT(slotExpr, controlExpr, "seed", slotIndex);
  if (rc_getLength(slotExpr) != 1)
    Rf_error("slot 'seed' must be of length 1");
  control.haveRngSeed = INTEGER(slotExpr)[0] != NA_INTEGER;
  if (control.haveRngSeed)
    control.rngSeed = static_cast<std::uint_least32_t>(INTEGER(slotExpr)[0]);

  UNPROTECT(1);
}

struct CscSlots {
  const int* pointers = NULL;
  const int* rows = NULL;
  const double* values = NULL;
  size_t numColumns = 0;
};

// Borrowed slots of a dgCMatrix; the structure is validated here because
// the engine trusts it (rows unique, ascending, and in range per column).
// \p rowCountMessage carries the caller's wording for a disagreeing row count:
// the default is creation's, which must not surface from a mutation call.
CscSlots parseCscMatrix(SEXP matrixExpr, size_t numObservations,
                        const char* rowCountMessage =
                          "number of rows of 'x' must equal length of 'y'") {
  CscSlots result;
  SEXP dimExpr = PROTECT(Rf_getAttrib(matrixExpr, Rf_install("Dim")));
  if (!Rf_isInteger(dimExpr) || rc_getLength(dimExpr) != 2)
    Rf_error("malformed sparse predictor matrix");
  if (static_cast<size_t>(INTEGER(dimExpr)[0]) != numObservations)
    Rf_error("%s", rowCountMessage);
  result.numColumns = static_cast<size_t>(INTEGER(dimExpr)[1]);

  SEXP pointersExpr = PROTECT(Rf_getAttrib(matrixExpr, Rf_install("p")));
  SEXP rowsExpr = PROTECT(Rf_getAttrib(matrixExpr, Rf_install("i")));
  SEXP valuesExpr = PROTECT(Rf_getAttrib(matrixExpr, Rf_install("x")));
  if (!Rf_isInteger(pointersExpr) || !Rf_isInteger(rowsExpr) ||
      !Rf_isReal(valuesExpr) ||
      static_cast<size_t>(rc_getLength(pointersExpr)) !=
        result.numColumns + 1)
    Rf_error("malformed sparse predictor matrix");
  const int* pointers = INTEGER(pointersExpr);
  const int* rows = INTEGER(rowsExpr);
  size_t numNonzero = static_cast<size_t>(rc_getLength(rowsExpr));
  if (pointers[0] != 0 || pointers[result.numColumns] < 0 ||
      static_cast<size_t>(pointers[result.numColumns]) != numNonzero ||
      static_cast<size_t>(rc_getLength(valuesExpr)) != numNonzero)
    Rf_error("malformed sparse predictor matrix");
  for (size_t j = 0; j < result.numColumns; ++j) {
    if (pointers[j + 1] < pointers[j])
      Rf_error("malformed sparse predictor matrix");
    for (int k = pointers[j]; k < pointers[j + 1]; ++k) {
      if (rows[k] < 0 ||
          static_cast<size_t>(rows[k]) >= numObservations ||
          (k > pointers[j] && rows[k] <= rows[k - 1]))
        Rf_error("malformed sparse predictor matrix");
    }
  }
  result.pointers = pointers;
  result.rows = rows;
  result.values = REAL(valuesExpr);
  UNPROTECT(4);
  return result;
}

// Code one dense container column into \p target as the zero-based doubles the
// retained coded matrix held: a factor's 1-based codes become
// as.integer(column) - 1 (NA preserved), a real column is copied verbatim. Any
// other type raises \p malformedMessage (the side's predictor-vs-test wording).
void codeDenseColumn(double* target, SEXP columnExpr, size_t numRows,
                     const char* malformedMessage) {
  if (Rf_isFactor(columnExpr)) {
    const int* codes = INTEGER(columnExpr);
    for (size_t i = 0; i < numRows; ++i)
      target[i] = codes[i] == NA_INTEGER
        ? NA_REAL : static_cast<double>(codes[i] - 1);
  } else if (Rf_isReal(columnExpr)) {
    std::memcpy(target, REAL(columnExpr), numRows * sizeof(double));
  } else {
    Rf_error("%s", malformedMessage);
  }
}

// The code channel's spelling of the same column: a factor's 1-based codes
// become codes[i] - 1 and its NA the channel's own missing marker, which the
// store's quantize sends to the reserved code a NaN would have taken. The
// column crosses as the integers it already is, so no cell is widened and
// narrowed again.
void codeDenseCodeColumn(std::int32_t* target, SEXP columnExpr,
                         size_t numRows) {
  const int* codes = INTEGER(columnExpr);
  for (size_t i = 0; i < numRows; ++i)
    target[i] = codes[i] == NA_INTEGER
      ? bartcore::naDenseCode : static_cast<std::int32_t>(codes[i] - 1);
}

// Map a mixed container's 1-based column map into engine column sources: a
// positive k names dense column k (stored as k - 1), a negative -k names CSC
// column k (stored as the engine's ~(k - 1), the negative value itself). An
// out-of-range entry raises \p malformedMessage (the side's wording).
void mapColumnSources(std::vector<std::int32_t>& out, const int* map,
                      size_t numPredictors, size_t numDenseColumns,
                      size_t numCscColumns, const char* malformedMessage) {
  out.resize(numPredictors);
  for (size_t j = 0; j < numPredictors; ++j) {
    // NA_INTEGER is INT_MIN, whose negation overflows, so the CSC arm bounds
    // the entry before it flips the sign rather than after
    if (map[j] > 0 && static_cast<size_t>(map[j]) <= numDenseColumns)
      out[j] = map[j] - 1;
    else if (map[j] < 0 && map[j] >= -static_cast<std::int64_t>(numCscColumns))
      out[j] = map[j];
    else
      Rf_error("%s", malformedMessage);
  }
}

// Assemble a mixed container's dense values and column-source map, the shared
// core of the three mixed call sites: code each dense column into
// \p denseAssembly via codeDenseColumn, publish its base through
// \p denseValues (null if empty), and fill \p columnSources via
// mapColumnSources. \p rowLengthMessage and \p malformedMessage carry the
// side's wording. The CSC slots and reference resolution stay at each call
// site (sparse requirement / resolve order differ).
//
// A non-null \p codeAssembly asks for the SPLIT layout instead: a factor
// column crosses as its own int32 level codes and \p denseChannels addresses
// each predictor's slice within the channel that holds it, so no factor cell
// is widened to a double and narrowed straight back. Both store builds ask,
// reading the result a column at a time; the MUTATION entrances take the
// single double block, which the view's identity channel addresses. The
// split layout packs both channels per PREDICTOR, which is what a view is
// indexed by, so \p denseChannels must be published whenever it is taken; a
// map naming one dense column twice then gives it a slot per predictor.
void parseMixedContainerBlock(SEXP denseExpr, const int* map,
                              size_t numPredictors, size_t numRows,
                              size_t numCscColumns,
                              std::vector<double>& denseAssembly,
                              const double*& denseValues,
                              std::vector<std::int32_t>& columnSources,
                              const char* rowLengthMessage,
                              const char* malformedMessage,
                              std::vector<std::int32_t>* codeAssembly = NULL,
                              std::vector<std::int32_t>* denseChannels = NULL) {
  size_t numDenseColumns = Rf_isNull(denseExpr)
    ? 0 : static_cast<size_t>(rc_getLength(denseExpr));
  // every dense column is shaped and typed here, mapped or not, so a
  // container is refused the same way whichever layout its consumer asked for
  for (size_t k = 0; k < numDenseColumns; ++k) {
    SEXP columnExpr = VECTOR_ELT(denseExpr, static_cast<R_xlen_t>(k));
    if (static_cast<size_t>(rc_getLength(columnExpr)) != numRows)
      Rf_error("%s", rowLengthMessage);
    if (!Rf_isFactor(columnExpr) && !Rf_isReal(columnExpr))
      Rf_error("%s", malformedMessage);
  }
  mapColumnSources(columnSources, map, numPredictors, numDenseColumns,
                   numCscColumns, malformedMessage);
  if (codeAssembly == NULL) {
    denseAssembly.resize(numDenseColumns * numRows);
    for (size_t k = 0; k < numDenseColumns; ++k)
      codeDenseColumn(denseAssembly.data() + k * numRows,
                      VECTOR_ELT(denseExpr, static_cast<R_xlen_t>(k)), numRows,
                      malformedMessage);
    denseValues = numDenseColumns > 0 ? denseAssembly.data() : NULL;
    return;
  }
  denseChannels->assign(numPredictors, 0);
  size_t numValueColumns = 0, numCodeColumns = 0;
  for (size_t j = 0; j < numPredictors; ++j) {
    // a CSC-backed column keeps its own negative source, which denseColumn
    // answers before it reads the channel map
    if (columnSources[j] < 0) {
      (*denseChannels)[j] = columnSources[j];
      continue;
    }
    SEXP columnExpr =
      VECTOR_ELT(denseExpr, static_cast<R_xlen_t>(columnSources[j]));
    (*denseChannels)[j] = Rf_isFactor(columnExpr)
      ? ~static_cast<std::int32_t>(numCodeColumns++)
      : static_cast<std::int32_t>(numValueColumns++);
  }
  denseAssembly.resize(numValueColumns * numRows);
  codeAssembly->resize(numCodeColumns * numRows);
  for (size_t j = 0; j < numPredictors; ++j) {
    if (columnSources[j] < 0) continue;
    SEXP columnExpr =
      VECTOR_ELT(denseExpr, static_cast<R_xlen_t>(columnSources[j]));
    std::int32_t channel = (*denseChannels)[j];
    if (channel < 0)
      codeDenseCodeColumn(
        codeAssembly->data() + static_cast<size_t>(~channel) * numRows,
        columnExpr, numRows);
    else
      codeDenseColumn(
        denseAssembly.data() + static_cast<size_t>(channel) * numRows,
        columnExpr, numRows, malformedMessage);
  }
  denseValues = numValueColumns > 0 ? denseAssembly.data() : NULL;
}

// Resolve each CSC-backed categorical column's reference code (and, for the
// training side via non-null \p categoryCountsOut, its level count K) from the
// per-sparse-column metadata in level order. \p boundMessage covers the
// redundant source-range check (unreachable: mapColumnSources already bounds
// it) and \p referenceMessage the [0, K) validation; both carry the side's
// wording.
void resolveCscCategoricalReferences(
    const bartcore::ColumnKind* columnTypes,
    const std::int32_t* columnSources, size_t numPredictors,
    const int* referenceMeta, const int* categoryCountMeta,
    size_t numSparseColumns,
    std::vector<bartcore::xint_t>& referenceCodesOut,
    std::vector<std::uint32_t>* categoryCountsOut, const char* boundMessage,
    const char* referenceMessage) {
  referenceCodesOut.assign(numPredictors, 0);
  if (categoryCountsOut != nullptr)
    categoryCountsOut->assign(numPredictors, 0);
  for (size_t j = 0; j < numPredictors; ++j) {
    if (columnTypes[j] != bartcore::ColumnKind::categorical ||
        columnSources[j] >= 0)
      continue;
    size_t source = static_cast<size_t>(~columnSources[j]);
    if (source >= numSparseColumns)
      Rf_error("%s", boundMessage);
    int count = categoryCountMeta[source];
    int reference = referenceMeta[source];
    if (count <= 0 || reference == NA_INTEGER || reference < 0 ||
        reference >= count)
      Rf_error("%s", referenceMessage);
    if (categoryCountsOut != nullptr)
      (*categoryCountsOut)[j] = static_cast<std::uint32_t>(count);
    referenceCodesOut[j] = static_cast<bartcore::xint_t>(reference);
  }
}

// Validate a mixed container's per-sparse-column reference metadata and borrow
// it: both fields must be integer vectors of one entry per CSC column, in the
// sparse block's column order - how every consumer indexes them. Shared by all
// three container funnels (creation and either mutation), each passing its own
// \p malformedMessage, so a container carrying a sparse block is refused where
// it arrives rather than taken at one entrance and refused at the next. The
// borrowed pointers ride the container, valid as long as it is protected.
void requireCscReferenceMeta(SEXP containerExpr, size_t numCscColumns,
                             const int*& referenceMeta,
                             const int*& categoryCountMeta,
                             const char* malformedMessage) {
  SEXP referenceExpr = rc_getListElement(containerExpr, "sparseReference");
  SEXP categoryCountExpr =
    rc_getListElement(containerExpr, "sparseCategoryCount");
  if (!Rf_isInteger(referenceExpr) || !Rf_isInteger(categoryCountExpr) ||
      static_cast<size_t>(rc_getLength(referenceExpr)) != numCscColumns ||
      static_cast<size_t>(rc_getLength(categoryCountExpr)) != numCscColumns)
    Rf_error("%s", malformedMessage);
  referenceMeta = INTEGER(referenceExpr);
  categoryCountMeta = INTEGER(categoryCountExpr);
}

// Parse an R-side mixed test container (a dbartsMixedMatrix as x.test) against
// the training cut grid the engine already holds: assemble the transient dense
// block (factors carrying zero-based codes), gather the CSC slices, and resolve
// each CSC-backed categorical column's reference code (the code its implicit
// rows take). numPredictors fixes the column count the container's map must
// match; columnTypes[j] marks whether predictor j is categorical. The store
// copies everything, so the outputs need only outlive the ensuing build call.
// Shared by the creation parse and the setTestPredictor/AndOffset mutations.
//
// The layout is always the SPLIT one: a dense factor column crosses as its own
// int32 level codes rather than widened into the double block. Every consumer
// reads the view a column at a time - the replay off the codes, the test-store
// build quantizing each column from the channel that holds it and retaining a
// double only where the column's values are real numbers.
void parseTestContainer(ParsedTestContainer& out, SEXP containerExpr,
                        size_t numPredictors,
                        const bartcore::ColumnKind* columnTypes) {
  SEXP denseExpr = PROTECT(rc_getListElement(containerExpr, "dense"));
  SEXP sparseExpr = PROTECT(rc_getListElement(containerExpr, "sparse"));
  SEXP mapExpr = PROTECT(rc_getListElement(containerExpr, "map"));
  if (!Rf_isInteger(mapExpr) ||
      static_cast<size_t>(rc_getLength(mapExpr)) != numPredictors)
    Rf_error("number of columns in 'x.test' must equal that of 'x'");
  SEXP numObsExpr = rc_getListElement(containerExpr, "numObservations");
  if (!Rf_isInteger(numObsExpr) || rc_getLength(numObsExpr) != 1 ||
      INTEGER(numObsExpr)[0] < 0)
    Rf_error("malformed mixed test container");
  size_t numTest = static_cast<size_t>(INTEGER(numObsExpr)[0]);
  out.view.numRows = numTest;
  out.view.numColumns = numPredictors;
  const int* map = INTEGER(mapExpr);

  bool hasSparse = Rf_inherits(sparseExpr, "dgCMatrix");
  if (!Rf_isNull(sparseExpr) && !hasSparse)
    Rf_error("malformed mixed test container");
  if (!Rf_isNull(denseExpr) && TYPEOF(denseExpr) != VECSXP)
    Rf_error("malformed mixed test container");
  CscSlots csc;
  if (hasSparse) csc = parseCscMatrix(sparseExpr, numTest);
  size_t numCscColumns = hasSparse ? csc.numColumns : 0;

  parseMixedContainerBlock(denseExpr, map, numPredictors, numTest,
                           numCscColumns, out.denseAssembly,
                           out.view.denseValues, out.columnSources,
                           "number of rows of 'x.test' columns must match",
                           "malformed mixed test container",
                           &out.codeAssembly, &out.denseChannels);
  out.view.columnSources = out.columnSources.data();
  // the split layout packs the double channel per predictor too, so the map
  // is what addresses either channel
  out.view.denseChannels = out.denseChannels.data();
  if (!out.codeAssembly.empty())
    out.view.denseCodes = out.codeAssembly.data();
  if (hasSparse) {
    out.view.cscColumnPointers = csc.pointers;
    out.view.cscRowIndices = csc.rows;
    out.view.cscValues = csc.values;
  }

  // Reference metadata is present whenever the container carries a sparse
  // block, independent of whether any CSC column happens to be
  // store-categorical: a non-NA reference against a store-ORDINAL column is
  // malformed at every funnel (rule 2), so the refusal below must not be
  // gated on a categorical column existing among this container's columns.
  const int* referenceMeta = nullptr;
  const int* categoryCountMeta = nullptr;
  if (hasSparse)
    requireCscReferenceMeta(containerExpr, numCscColumns, referenceMeta,
                            categoryCountMeta,
                            "sparse categorical test predictor columns require "
                            "reference metadata");
  // a non-NA reference against a store-ORDINAL column is refused
  // here, for every parseTestContainer caller (creation, setTestPredictor,
  // setTestPredictorAndOffset) alike, since columnTypes is the STORE's types
  // at mutation and the being-built types at creation
  refuseCscReferenceAgainstStore(columnTypes, out.columnSources.data(),
                                 numPredictors, referenceMeta, numCscColumns);

  // resolve the reference code per CSC-backed categorical test column (the code
  // its implicit rows take); the container's per-sparse-column metadata is
  // already in level order
  bool anyTestCscCategorical = false;
  for (size_t j = 0; j < numPredictors; ++j)
    if (columnTypes[j] == bartcore::ColumnKind::categorical &&
        out.view.sourceOf(j) < 0) {
      anyTestCscCategorical = true;
      break;
    }
  if (anyTestCscCategorical) {
    resolveCscCategoricalReferences(
      columnTypes, out.columnSources.data(), numPredictors, referenceMeta,
      categoryCountMeta, numCscColumns, out.cscReferenceCodes, nullptr,
      "malformed mixed test container",
      "sparse categorical test predictor columns require reference "
      "metadata");
    out.view.referenceCodes = out.cscReferenceCodes.data();
  }
  UNPROTECT(3);
}

// Whether a test-side argument carries its values sparsely, so it takes the
// resident container parse rather than the dense matrix one.
bool testSourceIsSparse(SEXP xTestExpr) {
  return Rf_inherits(xTestExpr, "dbartsMixedMatrix") ||
         Rf_inherits(xTestExpr, "dgCMatrix");
}

// A sparse test set at a read-only entrance (predict, tree replay): a mixed
// container parses as at every other test funnel, and a bare dgCMatrix is the
// all-CSC spelling of the same container - every column CSC-backed, implicit
// rows the zero its own storage means, no reference metadata to declare.
void parseTestSource(ParsedTestContainer& out, SEXP xTestExpr,
                     size_t numPredictors,
                     const bartcore::ColumnKind* storeTypes) {
  if (!Rf_inherits(xTestExpr, "dgCMatrix")) {
    // read-only: the replay reads the view a column at a time, so a dense
    // factor column crosses as its own codes
    parseTestContainer(out, xTestExpr, numPredictors, storeTypes);
    return;
  }
  SEXP dimExpr = PROTECT(Rf_getAttrib(xTestExpr, Rf_install("Dim")));
  if (!Rf_isInteger(dimExpr) || rc_getLength(dimExpr) != 2)
    Rf_error("malformed sparse predictor matrix");
  size_t numTest = static_cast<size_t>(INTEGER(dimExpr)[0]);
  UNPROTECT(1);
  CscSlots csc = parseCscMatrix(xTestExpr, numTest);
  if (csc.numColumns != numPredictors)
    Rf_error("number of columns in 'x.test' must equal that of 'x'");
  out.columnSources.resize(numPredictors);
  for (size_t j = 0; j < numPredictors; ++j)
    out.columnSources[j] = ~static_cast<std::int32_t>(j);
  out.view.numRows = numTest;
  out.view.numColumns = numPredictors;
  out.view.columnSources = out.columnSources.data();
  out.view.cscColumnPointers = csc.pointers;
  out.view.cscRowIndices = csc.rows;
  out.view.cscValues = csc.values;
}

// Mutation-side wording for the shared parse helpers; the creation-flavored
// texts they default to describe a design being built, not one being replaced.
const char* const mutationContainerMessage =
  "malformed mixed predictor container";
const char* const mutationReferenceMessage =
  "sparse categorical predictor columns require reference metadata";

// Parse a sparse mutation argument - a bare dgCMatrix or a dbartsMixedMatrix -
// into a borrowed view of \p numRows rows over the \p numColumns predictor
// columns it replaces. Returns false with \p out untouched for anything else,
// leaving the entrance to refuse it; \p shapeMessage is the entrance's own
// wording for a disagreeing shape.
bool parseMutationSource(ParsedMutationSource& out, SEXP xExpr, size_t numRows,
                         size_t numColumns, const char* shapeMessage) {
  if (Rf_inherits(xExpr, "dgCMatrix")) {
    CscSlots csc = parseCscMatrix(xExpr, numRows, shapeMessage);
    if (csc.numColumns != numColumns) Rf_error("%s", shapeMessage);
    out.columnSources.resize(numColumns);
    for (size_t j = 0; j < numColumns; ++j)
      out.columnSources[j] = ~static_cast<std::int32_t>(j);
    out.view.cscColumnPointers = csc.pointers;
    out.view.cscRowIndices = csc.rows;
    out.view.cscValues = csc.values;
  } else if (Rf_inherits(xExpr, "dbartsMixedMatrix")) {
    SEXP denseExpr = PROTECT(rc_getListElement(xExpr, "dense"));
    SEXP sparseExpr = PROTECT(rc_getListElement(xExpr, "sparse"));
    SEXP mapExpr = PROTECT(rc_getListElement(xExpr, "map"));
    if (!Rf_isInteger(mapExpr) ||
        static_cast<size_t>(rc_getLength(mapExpr)) != numColumns)
      Rf_error("%s", shapeMessage);
    bool hasSparse = Rf_inherits(sparseExpr, "dgCMatrix");
    if ((!Rf_isNull(sparseExpr) && !hasSparse) ||
        (!Rf_isNull(denseExpr) && TYPEOF(denseExpr) != VECSXP))
      Rf_error("%s", mutationContainerMessage);
    CscSlots csc;
    if (hasSparse) csc = parseCscMatrix(sparseExpr, numRows, shapeMessage);
    parseMixedContainerBlock(denseExpr, INTEGER(mapExpr), numColumns, numRows,
                             csc.numColumns, out.denseAssembly,
                             out.view.denseValues, out.columnSources,
                             shapeMessage, mutationContainerMessage);
    if (hasSparse) {
      out.view.cscColumnPointers = csc.pointers;
      out.view.cscRowIndices = csc.rows;
      out.view.cscValues = csc.values;
      requireCscReferenceMeta(xExpr, csc.numColumns, out.referenceMeta,
                              out.categoryCountMeta, mutationContainerMessage);
      out.numSparseColumns = csc.numColumns;
    }
    UNPROTECT(3);
  } else {
    return false;
  }
  out.view.numRows = numRows;
  out.view.numColumns = numColumns;
  out.view.columnSources = out.columnSources.data();
  return true;
}

// Ready a parsed mutation argument for the engine under the STORE's implicit
// rule: \p storeTypes gives the store's type of each column the argument
// names. A declared reference against a non-categorical store column is
// refused before anything is read; a categorical column's reference is
// resolved into the view, per argument column.
void prepareMutationSource(ParsedMutationSource& parsed,
                           const bartcore::ColumnKind* storeTypes) {
  size_t numColumns = parsed.view.numColumns;
  refuseCscReferenceAgainstStore(storeTypes, parsed.columnSources.data(),
                                 numColumns, parsed.referenceMeta,
                                 parsed.numSparseColumns);
  if (parsed.referenceMeta != NULL) {
    resolveCscCategoricalReferences(
      storeTypes, parsed.columnSources.data(), numColumns,
      parsed.referenceMeta, parsed.categoryCountMeta, parsed.numSparseColumns,
      parsed.referenceCodes, nullptr, mutationContainerMessage,
      mutationReferenceMessage);
    parsed.view.referenceCodes = parsed.referenceCodes.data();
  }
}

// validateColumnValues over argument column k of a mutation view, filling
// store column j, read in its own storage: a dense column whole, a CSC one as
// its stored values and then, when any row is absent, the value those rows
// read - the reference on a categorical column, so a reference past the
// store's level count is refused with the categorical message before the
// engine sees it. The messages and their order are the materialized column's.
void validateSourceColumnValues(const bartcore::ColumnStore& store, size_t j,
                                const bartcore::PredictorSource& view,
                                size_t k) {
  if (!store.isFactor(j)) return;
  std::int32_t which = view.sourceOf(k);
  if (which >= 0) {
    // the mutation parse assembles every dense column as doubles
    validateColumnValues(store, j, view.denseColumn(k).values, view.numRows);
    return;
  }
  size_t column = static_cast<size_t>(~which);
  int begin = view.cscColumnPointers[column];
  size_t numStored =
    static_cast<size_t>(view.cscColumnPointers[column + 1] - begin);
  validateColumnValues(store, j, view.cscValues + begin, numStored);
  if (numStored == view.numRows) return;
  double implicitValue = store.splitsBySubset(j)
    ? static_cast<double>(view.referenceCodeOf(k)) : 0.0;
  validateColumnValues(store, j, &implicitValue, 1);
}

// Route a parsed test container to the engine's typed test store (against the
// training cut grid, owning its raw). Returns false, store untouched, when a
// designated leaf covariate column would be CSC-backed - sparse storage serves
// no dense raw test covariate; the caller raises the leaf-covariate error. The
// build's own level-code refusal shares the return but reaches no caller here:
// validateTestContainerAgainstStore bounds every code first.
bool installTestContainer(bartcore::SamplerBase& sampler,
                          const ParsedTestContainer& parsed) {
  return sampler.setTestData(parsed.view);
}

// Take each factor column's declared level count from the per-column level
// tables attr(x, "factor.levels") carries (one list element per predictor,
// NULL where the column is not a factor). BOTH factor kinds read it: the
// level table is a property of the factor, not of the sample, so a level no
// training row observes still counts. Absent - no attribute, a wrong-length
// one, or a NULL entry - leaves the count 0, the spelling
// resolveCscCategoricalReferences already uses for "infer from the observed
// codes". A count a container already declared stays authoritative, which is
// what leaves every CSC-backed categorical column to the caller's resolution.
void readDeclaredCategoryCounts(ParsedData& data, SEXP factorLevelsExpr) {
  if (data.categoryCounts.empty())
    data.categoryCounts.assign(data.numPredictors, 0);
  if (TYPEOF(factorLevelsExpr) != VECSXP ||
      static_cast<size_t>(rc_getLength(factorLevelsExpr)) != data.numPredictors)
    return;
  for (size_t j = 0; j < data.numPredictors; ++j) {
    if (data.columnTypes[j] == bartcore::ColumnKind::numeric) continue;
    if (data.categoryCounts[j] != 0) continue;
    R_xlen_t numLevels =
      Rf_xlength(VECTOR_ELT(factorLevelsExpr, static_cast<R_xlen_t>(j)));
    // a table wider than the code type can hold declares nothing usable; the
    // inferred count then applies and the training bound stays maxCategories
    if (numLevels > 0 &&
        static_cast<size_t>(numLevels) <= bartcore::maxCategories)
      data.categoryCounts[j] = static_cast<std::uint32_t>(numLevels);
  }
}

// Reads a list of per-forest amplitude bases into the parsed data: entry f is
// forest f's n x q_f numeric matrix as R holds it, COLUMN-major and BORROWED,
// and a NULL entry is a forest that declares none (the dense all-ones column
// the engine synthesizes). A null or empty list leaves the channel empty,
// which is what marks a fit single-forest. Shared by the data-object slot and
// the internal creation entry, so the two read the same shape.
void readForestBases(SEXP basesExpr, ParsedData& data) {
  data.bases.clear();
  data.basisColumns.clear();
  if (Rf_isNull(basesExpr) || Rf_xlength(basesExpr) == 0) return;
  if (!Rf_isNewList(basesExpr))
    Rf_error("'bases' must be a list of per-forest basis matrices");
  R_xlen_t numForests = Rf_xlength(basesExpr);
  data.bases.resize(static_cast<size_t>(numForests), NULL);
  data.basisColumns.resize(static_cast<size_t>(numForests), 0);
  for (R_xlen_t f = 0; f < numForests; ++f) {
    SEXP basisExpr = VECTOR_ELT(basesExpr, f);
    if (Rf_isNull(basisExpr)) continue;
    if (!Rf_isReal(basisExpr))
      Rf_error("a 'bases' element must be a numeric matrix");
    R_xlen_t length = Rf_xlength(basisExpr);
    if (length == 0 || data.numObservations == 0 ||
        length % static_cast<R_xlen_t>(data.numObservations) != 0)
      Rf_error("a 'bases' element must have as many rows as 'y' has elements");
    data.bases[static_cast<size_t>(f)] = REAL(basisExpr);
    data.basisColumns[static_cast<size_t>(f)] =
      static_cast<size_t>(length) / data.numObservations;
  }
}

/// Reads a data object's cutPoints record into \p data: one entry per
/// predictor, NULL on an unordered factor, and otherwise a strictly
/// increasing grid of finite points, with its weights, when it has any, as
/// the entry's "mass" attribute (bartcore::cutMassIsValid). A NULL entry on a
/// column that splits by threshold leaves that column to derive its grid.
void readCutPointsRecord(ParsedData& data, SEXP recordExpr) {
  if (TYPEOF(recordExpr) != VECSXP ||
      static_cast<size_t>(Rf_xlength(recordExpr)) != data.numPredictors)
    Rf_error("the data's 'cutPoints' record must be NULL or a list with one "
             "entry per predictor");
  data.suppliedCutPoints.assign(data.numPredictors, std::vector<double>());
  data.suppliedCutMass.assign(data.numPredictors, std::vector<double>());
  SEXP massSymbol = Rf_install("mass");
  for (size_t j = 0; j < data.numPredictors; ++j) {
    SEXP entryExpr = VECTOR_ELT(recordExpr, static_cast<R_xlen_t>(j));
    if (Rf_isNull(entryExpr)) continue;
    std::vector<double>& points = data.suppliedCutPoints[j];
    if (Rf_isReal(entryExpr))
      points.assign(REAL(entryExpr), REAL(entryExpr) + Rf_xlength(entryExpr));
    bool valid = data.columnTypes[j] != bartcore::ColumnKind::categorical &&
      Rf_isReal(entryExpr) &&
      bartcore::cutGridIsValid(points.data(), points.size());
    if (!valid)
      Rf_error("the data's 'cutPoints' record for predictor %d must be NULL "
               "on an unordered factor and otherwise strictly increasing "
               "finite points",
               static_cast<int>(j + 1));
    SEXP massExpr = Rf_getAttrib(entryExpr, massSymbol);
    if (Rf_isNull(massExpr)) continue;
    std::vector<double>& mass = data.suppliedCutMass[j];
    if (Rf_isReal(massExpr))
      mass.assign(REAL(massExpr), REAL(massExpr) + Rf_xlength(massExpr));
    if (!Rf_isReal(massExpr) || mass.empty() ||
        !bartcore::cutMassIsValid(mass, points.size()))
      Rf_error("the data's 'cutPoints' record for predictor %d carries "
               "weights that are not %d finite values strictly increasing",
               static_cast<int>(j + 1), static_cast<int>(points.size() + 1));
  }
}

/// Reads a data object's standardization record into \p data: a list with
/// one entry per forest, NULL where its leaves take no covariate and
/// otherwise a list of "center" and "scale", one value per leaf covariate,
/// and "lengthscale" beside them for gp leaves. A center NA derives that
/// covariate, a scale NA marks one without spread and a lengthscale NA
/// derives that lengthscale. Only the first forest's leaves can take
/// covariates; R matches the record to them (checkDerivedRecord), and whether
/// the count is theirs is optionsFromParsed's to say.
void readStandardizationRecord(ParsedData& data, SEXP recordExpr) {
  const char* malformed =
    "the data's 'standardization' record must be NULL or a list with one "
    "entry per forest, NULL where a forest's leaves take no covariate and, "
    "for the one whose leaves do, a finite or NA 'center', a positive or NA "
    "'scale' and, for gp leaves, a positive or NA 'lengthscale', each one "
    "value per leaf covariate";
  if (TYPEOF(recordExpr) != VECSXP || Rf_xlength(recordExpr) == 0)
    Rf_error("%s", malformed);
  for (R_xlen_t f = 1; f < Rf_xlength(recordExpr); ++f)
    if (!Rf_isNull(VECTOR_ELT(recordExpr, f))) Rf_error("%s", malformed);
  SEXP entryExpr = VECTOR_ELT(recordExpr, 0);
  if (Rf_isNull(entryExpr)) return;
  if (TYPEOF(entryExpr) != VECSXP) Rf_error("%s", malformed);
  SEXP centersExpr = rc_getListElement(entryExpr, "center");
  SEXP scalesExpr = rc_getListElement(entryExpr, "scale");
  SEXP lengthscalesExpr = rc_getListElement(entryExpr, "lengthscale");
  bool lengthscales = !Rf_isNull(lengthscalesExpr);
  R_xlen_t q = Rf_isReal(centersExpr) ? Rf_xlength(centersExpr) : 0;
  bool valid = q > 0 && Rf_isReal(scalesExpr) && Rf_xlength(scalesExpr) == q &&
    (!lengthscales ||
     (Rf_isReal(lengthscalesExpr) && Rf_xlength(lengthscalesExpr) == q));
  // NaN is NA, or a value the engine derives; an infinity is neither
  for (R_xlen_t j = 0; valid && j < q; ++j) {
    double scale = REAL(scalesExpr)[j];
    double lengthscale = lengthscales ? REAL(lengthscalesExpr)[j] : 1.0;
    valid = !std::isinf(REAL(centersExpr)[j]) &&
      (std::isnan(scale) || (std::isfinite(scale) && scale > 0.0)) &&
      (std::isnan(lengthscale) ||
       (std::isfinite(lengthscale) && lengthscale > 0.0));
  }
  if (!valid) Rf_error("%s", malformed);
  data.suppliedLeafCenters.assign(REAL(centersExpr), REAL(centersExpr) + q);
  data.suppliedLeafScales.assign(REAL(scalesExpr), REAL(scalesExpr) + q);
  if (lengthscales)
    data.suppliedLeafLengthscales.assign(REAL(lengthscalesExpr),
                                         REAL(lengthscalesExpr) + q);
}

void parseData(ParsedData& data, SEXP dataExpr) {
  SEXP slotExpr;
  PROTECT_INDEX slotIndex;
  PROTECT_WITH_INDEX(R_NilValue, &slotIndex);

  REPROTECT_SLOT(slotExpr, dataExpr, "y", slotIndex);
  if (!Rf_isReal(slotExpr)) Rf_error("'y' must be numeric");
  if (rc_getLength(slotExpr) <= 0)
    Rf_error("length of y must be greater than 0");
  data.y = REAL(slotExpr);
  data.numObservations = rc_getLength(slotExpr);
  // The hot gather index is stored as bartcore::index_t (uint32); a subscript
  // n - 1 must fit. Unreachable in practice (predictor codes would be
  // terabytes first), but must not silently truncate.
  if (data.numObservations > static_cast<size_t>(UINT32_MAX))
    Rf_error("number of observations exceeds the %u index limit", UINT32_MAX);

  REPROTECT_SLOT(slotExpr, dataExpr, "x", slotIndex);
  // the per-column level tables the model-matrix builders attach (attr
  // "factor.levels", R/utility.R): one list element per predictor, NULL where
  // the column is not a factor, and present on a plain matrix, the dense
  // columnar container, and the mixed container alike. Read once here, while
  // slotExpr is still x, and resolved into declared category counts below,
  // where varTypes says which columns are categorical. Protected outright
  // rather than leaned on dataExpr's own protection, since the slot is
  // re-pointed at every field parsed after it.
  SEXP factorLevelsExpr =
    PROTECT(Rf_getAttrib(slotExpr, Rf_install("factor.levels")));
  if (Rf_inherits(slotExpr, "dgCMatrix")) {
    CscSlots csc = parseCscMatrix(slotExpr, data.numObservations);
    data.numPredictors = csc.numColumns;
    data.xIsSparse = true;
    // the all-CSC map: column j is CSC column j, the engine's ~j. Spelling the
    // identity out lets the bare matrix take the same mapped path a container
    // does, so nothing keys a rule on "no map means dense"
    data.columnSources.resize(data.numPredictors);
    for (size_t j = 0; j < data.numPredictors; ++j)
      data.columnSources[j] = ~static_cast<std::int32_t>(j);
    data.predictors.columnSources = data.columnSources.data();
    data.predictors.cscColumnPointers = csc.pointers;
    data.predictors.cscRowIndices = csc.rows;
    data.predictors.cscValues = csc.values;
  } else if (Rf_inherits(slotExpr, "dbartsMixedMatrix")) {
    SEXP denseExpr = PROTECT(rc_getListElement(slotExpr, "dense"));
    SEXP sparseExpr = PROTECT(rc_getListElement(slotExpr, "sparse"));
    SEXP mapExpr = PROTECT(rc_getListElement(slotExpr, "map"));
    if (!Rf_isInteger(mapExpr) || rc_getLength(mapExpr) == 0)
      Rf_error("malformed mixed predictor container");
    if (TYPEOF(denseExpr) == VECSXP && Rf_isNull(sparseExpr)) {
      // the dense columnar flavor (R/mixedMatrix.R): per-column vectors,
      // factors carrying their integer codes, no sparse part. Assemble the
      // transient contiguous block - the exact doubles the retained cbind
      // held - and take the plain dense path from here; build quantizes
      // into owned codes and retains nothing.
      data.numPredictors = rc_getLength(mapExpr);
      const int* map = INTEGER(mapExpr);
      size_t numDenseColumns = static_cast<size_t>(rc_getLength(denseExpr));
      // one pass to give each column its channel and its packed position
      // within it, a second to fill: a factor column crosses as its own
      // integer codes and costs 4 bytes a cell rather than 8, and the double
      // block shrinks to the columns that are genuinely real-valued
      data.denseChannels.resize(data.numPredictors);
      size_t numValueColumns = 0, numCodeColumns = 0;
      for (size_t j = 0; j < data.numPredictors; ++j) {
        if (map[j] < 1 || static_cast<size_t>(map[j]) > numDenseColumns)
          Rf_error("malformed mixed predictor container");
        SEXP columnExpr =
          VECTOR_ELT(denseExpr, static_cast<R_xlen_t>(map[j] - 1));
        if (static_cast<size_t>(rc_getLength(columnExpr)) !=
            data.numObservations)
          Rf_error("number of rows of 'x' must equal length of 'y'");
        data.denseChannels[j] = Rf_isFactor(columnExpr)
          ? ~static_cast<std::int32_t>(numCodeColumns++)
          : static_cast<std::int32_t>(numValueColumns++);
      }
      data.denseAssembly.resize(numValueColumns * data.numObservations);
      data.codeAssembly.resize(numCodeColumns * data.numObservations);
      for (size_t j = 0; j < data.numPredictors; ++j) {
        SEXP columnExpr =
          VECTOR_ELT(denseExpr, static_cast<R_xlen_t>(map[j] - 1));
        if (data.denseChannels[j] < 0)
          codeDenseCodeColumn(
            data.codeAssembly.data() +
              static_cast<size_t>(~data.denseChannels[j]) *
                data.numObservations,
            columnExpr, data.numObservations);
        else
          codeDenseColumn(
            data.denseAssembly.data() +
              static_cast<size_t>(data.denseChannels[j]) *
                data.numObservations,
            columnExpr, data.numObservations,
            "malformed mixed predictor container");
      }
      data.predictors.denseValues =
        numValueColumns > 0 ? data.denseAssembly.data() : NULL;
      // no factor column leaves the view the single dense block it has always
      // been, channel map and all
      if (numCodeColumns > 0) {
        data.predictors.denseCodes = data.codeAssembly.data();
        data.predictors.denseChannels = data.denseChannels.data();
      }
    } else {
      // the mixed flavor: a per-column dense list (factors carrying their
      // integer codes, or NULL for no dense columns), a dgCMatrix, and a
      // 1-based map - positive k names dense column k, negative -k sparse
      // column k, the engine's ~(k - 1). Assemble the transient values in the
      // split layout, a factor column as its own integer codes, which the
      // mapped build reads a column at a time - copying the real-valued ones
      // into the store and quantizing the factor ones straight off their
      // codes - so the assembly need only outlive the ensuing build call.
      if (!Rf_inherits(sparseExpr, "dgCMatrix"))
        Rf_error("malformed mixed predictor container");
      if (!Rf_isNull(denseExpr) && TYPEOF(denseExpr) != VECSXP)
        Rf_error("malformed mixed predictor container");
      CscSlots csc = parseCscMatrix(sparseExpr, data.numObservations);

      data.numPredictors = rc_getLength(mapExpr);
      const int* map = INTEGER(mapExpr);
      parseMixedContainerBlock(
        denseExpr, map, data.numPredictors, data.numObservations,
        csc.numColumns, data.denseAssembly, data.predictors.denseValues,
        data.columnSources,
        "number of rows of 'x' must equal length of 'y'",
        "malformed mixed predictor container", &data.codeAssembly,
        &data.denseChannels);
      data.xIsMixed = true;
      data.predictors.columnSources = data.columnSources.data();
      // the split layout packs the double channel per predictor too, so the
      // map is what addresses either channel
      data.predictors.denseChannels = data.denseChannels.data();
      if (!data.codeAssembly.empty())
        data.predictors.denseCodes = data.codeAssembly.data();
      data.predictors.cscColumnPointers = csc.pointers;
      data.predictors.cscRowIndices = csc.rows;
      data.predictors.cscValues = csc.values;

      // the per-sparse-column reference metadata a CSC-backed categorical
      // column needs, borrowed from the container (protected via dataExpr)
      requireCscReferenceMeta(slotExpr, csc.numColumns, data.cscReferenceMeta,
                              data.cscCategoryCountMeta,
                              "malformed mixed predictor container");
      data.numSparseColumns = csc.numColumns;
    }
    UNPROTECT(3);
  } else {
    if (!Rf_isReal(slotExpr)) Rf_error("'x' must be numeric");
    rc_assertDimConstraints(slotExpr, "dimensions of x", RC_LENGTH | RC_EQ,
                            rc_asRLength(2), RC_VALUE | RC_EQ,
                            static_cast<int>(data.numObservations), RC_END);
    int* dims = INTEGER(Rf_getAttrib(slotExpr, R_DimSymbol));
    data.predictors.denseValues = REAL(slotExpr);
    data.numPredictors = static_cast<size_t>(dims[1]);
  }
  data.predictors.numRows = data.numObservations;
  data.predictors.numColumns = data.numPredictors;

  REPROTECT_SLOT(slotExpr, dataExpr, "varTypes", slotIndex);
  rc_assertIntConstraints(slotExpr, "variable types", RC_LENGTH | RC_EQ,
                          rc_asRLength(data.numPredictors), RC_END);
  int* variableTypes = INTEGER(slotExpr);
  data.columnTypes.assign(data.numPredictors, bartcore::ColumnKind::numeric);
  for (size_t j = 0; j < data.numPredictors; ++j) {
    // the wire codes of ColumnKind, which the R side and the flat C API's
    // dbarts_column_type share; anything else is a malformed data object
    if (variableTypes[j] == 0) continue;
    if (variableTypes[j] == 1) {
      data.columnTypes[j] = bartcore::ColumnKind::categorical;
      data.anyCategorical = true;
    } else if (variableTypes[j] == 2) {
      data.columnTypes[j] = bartcore::ColumnKind::orderedFactor;
    } else {
      Rf_error("variable types must be 0 (numeric), 1 (categorical), or "
               "2 (ordered factor)");
    }
    data.anyFactor = true;
  }
  data.predictors.columnTypes =
    data.anyFactor ? data.columnTypes.data() : NULL;
  // keyed on the parse-time flavor, never on the map: a bare dgCMatrix carries
  // an all-CSC map exactly as a container's sparse columns do, and only the
  // former lacks the reference metadata a categorical column needs
  if (data.xIsSparse && data.anyCategorical)
    Rf_error("sparse predictor matrices must be entirely ordinal");
  if (data.xIsMixed && data.anyCategorical) {
    // a CSC-backed categorical column reaches the engine only with its level
    // count K and reference code, resolved here per predictor from the
    // container's per-sparse-column metadata - which the parse above required
    // of every container carrying a sparse block, so it is present here
    bool anyCscCategorical = false;
    for (size_t j = 0; j < data.numPredictors; ++j)
      if (data.columnTypes[j] == bartcore::ColumnKind::categorical &&
          data.columnSources[j] < 0) {
        anyCscCategorical = true;
        break;
      }
    if (anyCscCategorical) {
      resolveCscCategoricalReferences(
        data.columnTypes.data(), data.columnSources.data(),
        data.numPredictors, data.cscReferenceMeta, data.cscCategoryCountMeta,
        data.numSparseColumns, data.cscReferenceCodes,
        &data.categoryCounts, "malformed mixed predictor container",
        "sparse categorical predictor columns require reference "
        "metadata");
      data.predictors.referenceCodes = data.cscReferenceCodes.data();
    }
  }
  // the dense-backed categorical columns' declared counts, on top of whatever
  // the CSC resolution above settled (which stays authoritative for the
  // columns it owns - a container declares its own K)
  if (data.anyFactor) readDeclaredCategoryCounts(data, factorLevelsExpr);
  data.predictors.categoryCounts =
    data.categoryCounts.empty() ? NULL : data.categoryCounts.data();

  REPROTECT_SLOT(slotExpr, dataExpr, "x.test", slotIndex);
  if (rc_isS4Null(slotExpr) || Rf_isNull(slotExpr) ||
      rc_getLength(slotExpr) == 0) {
    data.numTestObservations = 0;
  } else if (Rf_inherits(slotExpr, "dbartsMixedMatrix")) {
    // the mixed test container parses against the training cut grid; the store
    // copies its raw, so the parsed sources ride in data (freed on an error
    // jump with it) rather than being pinned by the holder
    parseTestContainer(data.testContainer, slotExpr, data.numPredictors,
                       data.columnTypes.data());
    data.testIsMixed = true;
    data.testPredictors = data.testContainer.view;
    data.numTestObservations = data.testPredictors.numRows;
  } else {
    if (!Rf_isReal(slotExpr)) Rf_error("'x.test' must be numeric");
    rc_assertDimConstraints(slotExpr, "dimensions of x.test",
                            RC_LENGTH | RC_EQ, rc_asRLength(2), RC_NA,
                            RC_VALUE | RC_EQ,
                            static_cast<int>(data.numPredictors), RC_END);
    int* testDims = INTEGER(Rf_getAttrib(slotExpr, R_DimSymbol));
    data.numTestObservations = static_cast<size_t>(testDims[0]);
    data.testPredictors = bartcore::densePredictorSource(
      REAL(slotExpr), data.numTestObservations, data.numPredictors);
  }

  REPROTECT_SLOT(slotExpr, dataExpr, "weights", slotIndex);
  if (rc_isS4Null(slotExpr) || Rf_isNull(slotExpr) ||
      rc_getLength(slotExpr) == 0) {
    data.weights = NULL;
  } else {
    rc_assertDoubleConstraints(slotExpr, "weights", RC_LENGTH | RC_EQ,
                               rc_asRLength(data.numObservations), RC_END);
    data.weights = REAL(slotExpr);
  }

  REPROTECT_SLOT(slotExpr, dataExpr, "offset", slotIndex);
  if (rc_isS4Null(slotExpr) || Rf_isNull(slotExpr) ||
      rc_getLength(slotExpr) == 0) {
    data.offset = NULL;
  } else {
    rc_assertDoubleConstraints(slotExpr, "offset", RC_LENGTH | RC_EQ,
                               rc_asRLength(data.numObservations), RC_END);
    data.offset = REAL(slotExpr);
  }

  REPROTECT_SLOT(slotExpr, dataExpr, "offset.test", slotIndex);
  if (rc_isS4Null(slotExpr) || Rf_isNull(slotExpr) ||
      rc_getLength(slotExpr) == 0) {
    data.testOffset = NULL;
  } else {
    rc_assertDoubleConstraints(slotExpr, "test offset", RC_LENGTH | RC_EQ,
                               rc_asRLength(data.numTestObservations),
                               RC_END);
    data.testOffset = REAL(slotExpr);
  }

  // the per-forest amplitude bases ride the data object beside the weights they
  // mirror; absent (the usual case) leaves the list empty and every
  // single-forest path unchanged
  REPROTECT_SLOT(slotExpr, dataExpr, "useQuantiles", slotIndex);
  data.useQuantiles = Rf_isLogical(slotExpr) && Rf_xlength(slotExpr) == 1 &&
                      LOGICAL(slotExpr)[0] == TRUE;

  REPROTECT_SLOT(slotExpr, dataExpr, "bases", slotIndex);
  readForestBases(rc_isS4Null(slotExpr) ? R_NilValue : slotExpr, data);
  // a forest's kind: levels where the object records a factor's levels for
  // it, which an object saved before the slot existed records for none
  data.basisKinds.assign(data.bases.size(), bartcore::ForestKind::none);
  bool hasLevels = R_has_slot(dataExpr, Rf_install("basis.levels"));
  if (hasLevels) REPROTECT_SLOT(slotExpr, dataExpr, "basis.levels", slotIndex);
  for (size_t f = 0; f < data.bases.size(); ++f) {
    if (data.bases[f] == NULL) continue;
    bool levels = hasLevels && Rf_isNewList(slotExpr) &&
                  static_cast<R_xlen_t>(f) < Rf_xlength(slotExpr) &&
                  !Rf_isNull(VECTOR_ELT(slotExpr, static_cast<R_xlen_t>(f)));
    data.basisKinds[f] = levels ? bartcore::ForestKind::levels
                                : bartcore::ForestKind::numeric;
  }
  // a numeric column's scale as the sampler first created on the object took
  // it, which an object saved before the slot existed records for none
  data.basisScales.assign(data.bases.size(), R_NilValue);
  if (R_has_slot(dataExpr, Rf_install("basis.scale"))) {
    REPROTECT_SLOT(slotExpr, dataExpr, "basis.scale", slotIndex);
    if (Rf_isNewList(slotExpr))
      for (size_t f = 0; f < data.bases.size() &&
                         static_cast<R_xlen_t>(f) < Rf_xlength(slotExpr);
           ++f)
        data.basisScales[f] = VECTOR_ELT(slotExpr, static_cast<R_xlen_t>(f));
  }

  REPROTECT_SLOT(slotExpr, dataExpr, "sigma", slotIndex);
  data.sigmaEstimate = rc_getDouble(
    slotExpr, "sigma estimate", RC_LENGTH | RC_EQ, rc_asRLength(1),
    RC_NA | RC_YES, RC_VALUE | RC_GT, 0.0, RC_END);

  REPROTECT_SLOT(slotExpr, dataExpr, "n.cuts", slotIndex);
  rc_assertIntConstraints(slotExpr, "maximum number of cuts",
                          RC_LENGTH | RC_EQ,
                          rc_asRLength(data.numPredictors), RC_END);
  int* maxNumCuts = INTEGER(slotExpr);
  data.maxNumCuts.resize(data.numPredictors);
  for (size_t j = 0; j < data.numPredictors; ++j) {
    // named here rather than left to the store's own refusal, which travels
    // as a status and would reach the caller as the generic specification
    // error; the factor level ceilings refuse by name the same way. NA is
    // INT_MIN, so it lands in the first arm
    if (maxNumCuts[j] < 1)
      Rf_error("'n.cuts' of %d for predictor %d is below one, the fewest cuts "
               "a predictor's grid can carry",
               maxNumCuts[j], static_cast<int>(j + 1));
    if (static_cast<uint32_t>(maxNumCuts[j]) >
        bartcore::maxNumCutsRepresentable)
      Rf_error("'n.cuts' of %d for predictor %d is over the cap of %u, the "
               "most cuts a predictor's grid can carry",
               maxNumCuts[j], static_cast<int>(j + 1),
               bartcore::maxNumCutsRepresentable);
    data.maxNumCuts[j] = static_cast<uint32_t>(maxNumCuts[j]);
  }

  // a data object saved before the slot existed has none
  if (R_has_slot(dataExpr, Rf_install("missing.seen"))) {
    REPROTECT_SLOT(slotExpr, dataExpr, "missing.seen", slotIndex);
    if (!rc_isS4Null(slotExpr) && !Rf_isNull(slotExpr)) {
      bool valid = Rf_isLogical(slotExpr) &&
        static_cast<size_t>(Rf_xlength(slotExpr)) == data.numPredictors;
      for (size_t j = 0; valid && j < data.numPredictors; ++j)
        valid = LOGICAL(slotExpr)[j] != NA_LOGICAL;
      if (!valid)
        Rf_error("'missing.seen' must be NULL or a logical vector with one "
                 "element per predictor and no NA");
      data.missingSeen.resize(data.numPredictors);
      for (size_t j = 0; j < data.numPredictors; ++j)
        data.missingSeen[j] = LOGICAL(slotExpr)[j] != 0 ? 1 : 0;
    }
  }

  // the derived values the object records for its sampler; an object saved
  // before the slots existed records none and derives them. The R surface
  // holds a record to the data before any creation (checkDerivedRecord), so
  // these refusals are the backstop for a caller that skips it
  if (R_has_slot(dataExpr, Rf_install("cutPoints"))) {
    REPROTECT_SLOT(slotExpr, dataExpr, "cutPoints", slotIndex);
    if (!rc_isS4Null(slotExpr) && !Rf_isNull(slotExpr))
      readCutPointsRecord(data, slotExpr);
  }
  if (R_has_slot(dataExpr, Rf_install("forest.calibration"))) {
    REPROTECT_SLOT(slotExpr, dataExpr, "forest.calibration", slotIndex);
    if (!rc_isS4Null(slotExpr) && !Rf_isNull(slotExpr)) {
      if (!Rf_isReal(slotExpr) || Rf_xlength(slotExpr) != 2 ||
          !std::isfinite(REAL(slotExpr)[0]) || REAL(slotExpr)[0] <= 0.0 ||
          !std::isfinite(REAL(slotExpr)[1]) || REAL(slotExpr)[1] <= 0.0)
        Rf_error("the data's 'forest.calibration' record must be NULL or two "
                 "positive finite numbers, the anchor and the unit");
      data.forestAnchor = REAL(slotExpr)[0];
      data.forestUnit = REAL(slotExpr)[1];
    }
  }
  if (R_has_slot(dataExpr, Rf_install("standardization"))) {
    REPROTECT_SLOT(slotExpr, dataExpr, "standardization", slotIndex);
    if (!rc_isS4Null(slotExpr) && !Rf_isNull(slotExpr))
      readStandardizationRecord(data, slotExpr);
  }

  UNPROTECT(2);  // the slot index and the factor level tables
}

/// A mixture: the six canonical probabilities in order, resolved R-side, so
/// the read is positional. The control's slot and a forest's own entry are
/// both read here, with the same checks.
void parseMixture(bartcore::MoveSettings& settings, SEXP probsExpr) {
  rc_assertDoubleConstraints(probsExpr, "proposal probabilities",
                             RC_LENGTH | RC_EQ, rc_asRLength(6), RC_END);
  const double* probs = REAL(probsExpr);
  // the five structural moves, then birth against death within a birth/death
  // move; a monotone forest is birth/death-only (birth_death == 1), permitted
  for (std::size_t i = 0; i < 5; ++i)
    if (ISNAN(probs[i]) || probs[i] < 0.0 || probs[i] > 1.0)
      Rf_error("rule proposal probabilities must be in [0, 1]");
  settings.birthOrDeathProbability = probs[0];
  settings.swapProbability = probs[1];
  settings.changeProbability = probs[2];
  settings.perturbProbability = probs[3];
  settings.ruleGibbsProbability = probs[4];
  settings.birthProbability = probs[5];
  // all five exactly zero is the frozen mixture: no structural proposal is
  // made and the tree structures stand, so there is no share to normalize
  const double structuralProbability =
    settings.birthOrDeathProbability + settings.swapProbability +
    settings.changeProbability + settings.perturbProbability +
    settings.ruleGibbsProbability;
  if (structuralProbability != 0.0 &&
      std::fabs(structuralProbability - 1.0) >= sumToOneTolerance)
    Rf_error("rule proposal probabilities must sum to 1.0");
  if (!(settings.birthProbability > 0.0) || !(settings.birthProbability < 1.0))
    Rf_error("probability of birth in birth/death rule must be in (0, 1)");
}

/// A perturb window, a double so it can hold Inf; anything at or above the
/// cut cap is the cap, exactly so, the window being clipped to the node's
/// interval, and the cap keeps current + width inside int32_t. An integer is
/// taken as its value.
void parsePerturbWidth(bartcore::MoveSettings& settings, SEXP widthExpr) {
  if ((TYPEOF(widthExpr) != REALSXP && TYPEOF(widthExpr) != INTSXP) ||
      XLENGTH(widthExpr) != 1)
    Rf_error("'n.perturb.cuts' must be a single number");
  double width = TYPEOF(widthExpr) == REALSXP
    ? REAL(widthExpr)[0]
    : (INTEGER(widthExpr)[0] == NA_INTEGER
         ? NA_REAL
         : static_cast<double>(INTEGER(widthExpr)[0]));
  if (ISNAN(width) || !(width >= 1.0) || width != std::floor(width))
    Rf_error("'n.perturb.cuts' must be a positive whole number or Inf");
  settings.perturbWidth =
    width >= static_cast<double>(bartcore::maxNumCutsRepresentable)
      ? static_cast<int32_t>(bartcore::maxNumCutsRepresentable)
      : static_cast<int32_t>(width);
}

/// The control's mixture and perturb window, which every forest stating none
/// of its own runs (resolveMoveSettings).
void parseControlMoves(bartcore::MoveSettings& settings, SEXP controlExpr) {
  SEXP slotExpr =
    PROTECT(Rf_getAttrib(controlExpr, Rf_install("proposal.probs")));
  parseMixture(settings, slotExpr);
  slotExpr = Rf_getAttrib(controlExpr, Rf_install("n.perturb.cuts"));
  parsePerturbWidth(settings, slotExpr);
  UNPROTECT(1);
}

/// The tree-move mixture and the perturb window are control settings, read
/// onto the model the engine is built with and setModel installs.
void parseProposalProbs(ParsedModel& model, SEXP controlExpr) {
  bartcore::MoveSettings settings;
  parseControlMoves(settings, controlExpr);
  model.birthOrDeathProbability = settings.birthOrDeathProbability;
  model.swapProbability = settings.swapProbability;
  model.changeProbability = settings.changeProbability;
  model.perturbProbability = settings.perturbProbability;
  model.perturbWidth = settings.perturbWidth;
  model.ruleGibbsProbability = settings.ruleGibbsProbability;
  model.birthProbability = settings.birthProbability;
}

/// A monotone sampler proposes birth and death only: swap, change, perturb and
/// rule_gibbs would each score a constrained integral over more than two
/// leaves, which the constrained leaf does not provide. Keyed on the engine's
/// leaf kind rather than on the incoming model, so no model or control can
/// install such a mixture on a monotone sampler. The all-zero frozen mixture
/// proposes nothing and stays allowed.
bool proposalMixIsRefused(bartcore::LeafModelKind kind,
                          const ParsedModel& model) {
  return kind == bartcore::LeafModelKind::monotone &&
         (model.swapProbability != 0.0 || model.changeProbability != 0.0 ||
          model.perturbProbability != 0.0 ||
          model.ruleGibbsProbability != 0.0);
}

const char* const monotoneProposalMixMessage =
  "a monotone sampler proposes only birth and death moves: 'proposal.probs' "
  "must give swap, change, perturb and rule_gibbs zero probability";

/// proposalMixIsRefused on one forest's resolved settings.
bool proposalMixIsRefused(bartcore::LeafModelKind kind,
                          const bartcore::MoveSettings& settings) {
  return kind == bartcore::LeafModelKind::monotone &&
         (settings.swapProbability != 0.0 ||
          settings.changeProbability != 0.0 ||
          settings.perturbProbability != 0.0 ||
          settings.ruleGibbsProbability != 0.0);
}

/// The move settings as the bridge reads them: the control's own, which every
/// forest stating none of its own runs, and each forest's from the `moves` of
/// its record on the model, and the variance record's, where the R surface
/// wrote any. An entry is list(proposal.probs = , n.perturb.cuts = ,
/// levelGibbs = ), each NULL where the forest states none, and a stated NA
/// levelGibbs is automatic; the variance forest's carries no mode. Parsed
/// whole before anything is created or written, so a malformed record raises
/// with nothing to undo.
struct MoveRecord {
  bartcore::MoveSettings control;
  bool present = false;
  // one per entry of the record's forests list, each over the control's
  std::vector<bartcore::MoveSettings> forests;
  bool hasVariance = false;
  bartcore::MoveSettings variance;
};

/// One record entry, written over the control's settings already in
/// \p settings. The variance forest's entry carries no mode.
void parseMoveEntry(bartcore::MoveSettings& settings, SEXP entryExpr,
                    bool readsMode) {
  if (!Rf_isNewList(entryExpr))
    Rf_error("a forest record's 'moves' must be a list");
  SEXP probsExpr = rc_getListElement(entryExpr, "proposal.probs");
  if (!Rf_isNull(probsExpr)) parseMixture(settings, probsExpr);
  SEXP widthExpr = rc_getListElement(entryExpr, "n.perturb.cuts");
  if (!Rf_isNull(widthExpr)) parsePerturbWidth(settings, widthExpr);
  SEXP modeExpr = rc_getListElement(entryExpr, "levelGibbs");
  if (readsMode && !Rf_isNull(modeExpr))
    settings.levelGibbs = parseLevelGibbs(modeExpr);
}

/// The variance record's move settings, R_NilValue where the model has no
/// variance forest or it states none.
SEXP varianceMoves(SEXP modelExpr) {
  SEXP varianceRecordExpr = PROTECT(slotOrNull(modelExpr, "variance"));
  SEXP movesExpr = Rf_isNull(varianceRecordExpr)
    ? R_NilValue : slotOrNull(varianceRecordExpr, "moves");
  UNPROTECT(1);
  return movesExpr;
}

/// Whether any forest of the model, its variance forest included, carries
/// move settings of its own.
bool modelStatesMoves(SEXP modelExpr) {
  SEXP forestsExpr = PROTECT(slotOrNull(modelExpr, "forests"));
  if (!Rf_isNewList(forestsExpr))
    Rf_error("the model's 'forests' must be a list of forest records");
  bool statesMoves = !Rf_isNull(varianceMoves(modelExpr));
  for (R_xlen_t f = 0; !statesMoves && f < XLENGTH(forestsExpr); ++f)
    statesMoves = !Rf_isNull(slotOrNull(VECTOR_ELT(forestsExpr, f), "moves"));
  UNPROTECT(1);
  return statesMoves;
}

void parseMoveRecord(MoveRecord& record, SEXP controlExpr, SEXP modelExpr) {
  parseControlMoves(record.control, controlExpr);
  SEXP slotExpr = PROTECT(Rf_getAttrib(controlExpr, Rf_install("levelGibbs")));
  record.control.levelGibbs = parseLevelGibbs(slotExpr);
  UNPROTECT(1);
  record.present = modelStatesMoves(modelExpr);
  SEXP forestsExpr = PROTECT(slotOrNull(modelExpr, "forests"));
  SEXP varianceExpr = PROTECT(varianceMoves(modelExpr));
  R_xlen_t numForests = XLENGTH(forestsExpr);
  record.forests.clear();
  record.hasVariance = false;
  record.variance = record.control;
  if (record.present) {
    record.forests.assign(static_cast<std::size_t>(numForests),
                          record.control);
    for (R_xlen_t f = 0; f < numForests; ++f) {
      SEXP entryExpr =
        PROTECT(slotOrNull(VECTOR_ELT(forestsExpr, f), "moves"));
      if (!Rf_isNull(entryExpr))
        parseMoveEntry(record.forests[static_cast<std::size_t>(f)], entryExpr,
                       true);
      UNPROTECT(1);
    }
    record.hasVariance = !Rf_isNull(varianceExpr);
    if (record.hasVariance)
      parseMoveEntry(record.variance, varianceExpr, false);
  }
  UNPROTECT(2);
}

const char* const moveRecordMismatchMessage =
  "the model's per-forest move settings do not match this sampler's forests";

/// Fits a parsed record to a sampler: \p forests receives the settings in
/// force on each mean forest and \p variance the variance forest's, a
/// forest's own where its entry states one and the control's otherwise. A
/// multinomial sampler's record holds exactly one entry, which covers every
/// category forest, and no variance entry; every other sampler's holds one
/// entry per mean forest. Returns the refusal, or null; writes nothing to the
/// engine.
const char* resolveMoveSettings(std::vector<bartcore::MoveSettings>& forests,
                                bartcore::MoveSettings& variance,
                                const MoveRecord& record,
                                const bartcore::SamplerShape& shape) {
  forests.assign(shape.numForests, record.control);
  variance = record.control;
  if (record.present) {
    bool multinomial = shape.supportsCountsMutation;
    std::size_t numEntries = multinomial ? 1 : shape.numForests;
    if (record.forests.size() != numEntries ||
        (record.hasVariance && !shape.hasVarianceForest))
      return moveRecordMismatchMessage;
    for (std::size_t f = 0; f < shape.numForests; ++f)
      forests[f] = record.forests[multinomial ? 0 : f];
    variance = record.variance;
  }
  for (const bartcore::MoveSettings& settings : forests)
    if (proposalMixIsRefused(shape.leafModel, settings))
      return monotoneProposalMixMessage;
  return nullptr;
}

/// Installs resolved settings on every chain. The counts were fitted to the
/// sampler's shape by resolveMoveSettings, so this cannot be refused.
void installMoveSettings(bartcore::SamplerBase& sampler,
                         const std::vector<bartcore::MoveSettings>& forests,
                         const bartcore::MoveSettings& variance) {
  sampler.setMoveSettings(
    forests, sampler.shape().hasVarianceForest ? &variance : nullptr);
}

/// The monotone constraint is part of the leaf model's instantiation, so a
/// model given to setModel must carry the sampler's own: the same directions
/// and prior on a monotone sampler, none on an unconstrained one. Returns the
/// refusal, or null.
const char* monotoneModelChangeRefusal(const bartcore::SamplerShape& shape,
                                       const ParsedModel& model,
                                       std::size_t numPredictors) {
  bool constrained = false;
  for (std::int8_t d : model.monotoneDirections) constrained |= d != 0;
  if (shape.monotoneDirections == nullptr)
    return constrained
      ? "a monotone constraint is fixed when a sampler is created, and this "
        "sampler has none; make a new sampler instead"
      : nullptr;
  if (model.monotoneDirections.empty())
    return "this sampler's monotone constraint is fixed when it is created, "
           "and the model carries none; give it the sampler's own 'monotone'";
  if (model.monotoneDirections.size() != numPredictors ||
      !std::equal(model.monotoneDirections.begin(),
                  model.monotoneDirections.end(), shape.monotoneDirections))
    return "the monotone directions are fixed when a sampler is created; make "
           "a new sampler instead";
  if (model.monotonePrior != shape.monotonePrior)
    return "the monotone prior is fixed when a sampler is created; make a new "
           "sampler instead";
  return nullptr;
}

void parseModel(ParsedModel& model, SEXP modelExpr, size_t numPredictors) {
  SEXP slotExpr;
  PROTECT_INDEX slotIndex;
  PROTECT_WITH_INDEX(R_NilValue, &slotIndex);

  REPROTECT_SLOT(slotExpr, modelExpr, "leaf.scale", slotIndex);
  model.nodeScale = rc_getDouble(
    slotExpr, "scale of leaf prior", RC_LENGTH | RC_EQ, rc_asRLength(1),
    RC_VALUE | RC_GT, 0.0, RC_END);

  // the named calibration, response units. NA is the unnamed default, which
  // the engine reads off the same non-finite test that lets a NaN through;
  // anything else must be usable as a dividend, so infinity is refused here
  // alongside the R validity method's own check.
  REPROTECT_SLOT(slotExpr, modelExpr, "prior.scale", slotIndex);
  double priorScale = rc_getDouble(
    slotExpr, "named prior scale", RC_LENGTH | RC_EQ, rc_asRLength(1),
    RC_NA | RC_YES, RC_VALUE | RC_GT, 0.0, RC_END);
  if (!ISNAN(priorScale) && !std::isfinite(priorScale))
    Rf_error("named prior scale must be NA or a positive finite number");

  // monotone (mBART) directions ride the model as a per-predictor integer
  // attribute the R surface resolves; absent or all-zero keeps the
  // unconstrained constant leaf
  REPROTECT_SLOT(slotExpr, modelExpr, "monotone", slotIndex);
  if (!Rf_isNull(slotExpr) && rc_getLength(slotExpr) > 0) {
    if (static_cast<size_t>(rc_getLength(slotExpr)) != numPredictors)
      Rf_error("length of monotone directions must equal number of predictors");
    if (!Rf_isInteger(slotExpr))
      Rf_error("monotone directions must be resolved integer signs");
    const int* directions = INTEGER(slotExpr);
    model.monotoneDirections.resize(numPredictors);
    for (size_t j = 0; j < numPredictors; ++j) {
      if (directions[j] < -1 || directions[j] > 1)
        Rf_error("monotone directions must be -1, 0, or 1");
      model.monotoneDirections[j] = static_cast<std::int8_t>(directions[j]);
    }
    // the prior rides beside the directions, so creation, copy and reload
    // all read it off the model; the R surface always sets it
    REPROTECT_SLOT(slotExpr, modelExpr, "monotone.prior", slotIndex);
    if (!Rf_isString(slotExpr) || rc_getLength(slotExpr) != 1 ||
        STRING_ELT(slotExpr, 0) == NA_STRING)
      Rf_error("monotone prior must be \"leaf\" or \"joint\"");
    const char* prior = CHAR(STRING_ELT(slotExpr, 0));
    if (std::strcmp(prior, "leaf") == 0)
      model.monotonePrior = 0;
    else if (std::strcmp(prior, "joint") == 0)
      model.monotonePrior = 1;
    else
      Rf_error("monotone prior must be \"leaf\" or \"joint\"");
  }

  // column restriction: a model attribute the R surface resolves to the
  // 1-based columns the single forest may split on, as the variance forest's
  // ride its model record. Absent leaves every column available,
  // byte-for-byte unchanged.
  REPROTECT_SLOT(slotExpr, modelExpr, "forest.columns", slotIndex);
  if (!Rf_isNull(slotExpr)) {
    if (!Rf_isInteger(slotExpr) || rc_getLength(slotExpr) == 0)
      Rf_error("forest columns must be resolved integer indices");
    R_xlen_t numColumns = rc_getLength(slotExpr);
    model.forestColumns.resize(static_cast<size_t>(numColumns));
    for (R_xlen_t j = 0; j < numColumns; ++j) {
      int column = INTEGER(slotExpr)[j];
      if (column < 1 || static_cast<size_t>(column) > numPredictors)
        Rf_error("forest column index out of range");
      model.forestColumns[static_cast<size_t>(j)] =
        static_cast<size_t>(column - 1);
    }
  }

  // interaction constraint: two model attributes the R surface resolves - a
  // scalar max order and a 2 x k integer matrix of 0-based forbidden pairs
  // (column-major, so INTEGER() is the flat (a, b) pair stream the engine
  // reads). Absent leaves the availability path byte-for-byte unchanged.
  REPROTECT_SLOT(slotExpr, modelExpr, "interaction.max.order", slotIndex);
  if (!Rf_isNull(slotExpr) && rc_getLength(slotExpr) > 0)
    model.interactionMaxOrder = static_cast<size_t>(rc_getInt(
      slotExpr, "interaction max order", RC_LENGTH | RC_EQ, rc_asRLength(1),
      RC_VALUE | RC_GEQ, 0, RC_END));

  REPROTECT_SLOT(slotExpr, modelExpr, "interaction.forbidden", slotIndex);
  if (!Rf_isNull(slotExpr) && rc_getLength(slotExpr) > 0) {
    if (!Rf_isInteger(slotExpr))
      Rf_error("interaction forbidden pairs must be resolved integer indices");
    R_xlen_t numEntries = rc_getLength(slotExpr);
    if (numEntries % 2 != 0)
      Rf_error("interaction forbidden pairs must come in (a, b) pairs");
    const int* forbidden = INTEGER(slotExpr);
    model.interactionForbiddenPairs.resize(static_cast<size_t>(numEntries));
    for (R_xlen_t j = 0; j < numEntries; ++j) {
      if (forbidden[j] < 0 ||
          static_cast<size_t>(forbidden[j]) >= numPredictors)
        Rf_error("interaction forbidden pair column out of range");
      model.interactionForbiddenPairs[static_cast<size_t>(j)] =
        static_cast<size_t>(forbidden[j]);
    }
  }

  // block-additive constraint (per-tree column grouping): two resolved model attributes - a
  // per-column 0-based group index (length numPredictors; negative = no block)
  // and a per-group tree capacity. Absent leaves every tree unrestricted,
  // byte-for-byte unchanged. The R surface validates the total disjoint partition
  // and the capacity sum; here we range-check defensively.
  REPROTECT_SLOT(slotExpr, modelExpr, "block.of.column", slotIndex);
  if (!Rf_isNull(slotExpr) && rc_getLength(slotExpr) > 0) {
    if (!Rf_isInteger(slotExpr))
      Rf_error("block column groups must be resolved integer indices");
    if (static_cast<size_t>(rc_getLength(slotExpr)) != numPredictors)
      Rf_error("block column groups must have one entry per predictor");
    const int* groups = INTEGER(slotExpr);
    model.blockOfColumn.assign(groups, groups + numPredictors);
  }

  REPROTECT_SLOT(slotExpr, modelExpr, "block.tree.counts", slotIndex);
  if (!Rf_isNull(slotExpr) && rc_getLength(slotExpr) > 0) {
    if (!Rf_isInteger(slotExpr))
      Rf_error("block tree counts must be resolved integers");
    R_xlen_t numBlocks = rc_getLength(slotExpr);
    const int* counts = INTEGER(slotExpr);
    model.blockTreeCounts.resize(static_cast<size_t>(numBlocks));
    for (R_xlen_t g = 0; g < numBlocks; ++g) {
      if (counts[g] <= 0) Rf_error("block tree counts must be positive");
      model.blockTreeCounts[static_cast<size_t>(g)] =
        static_cast<size_t>(counts[g]);
    }
    for (int32_t group : model.blockOfColumn)
      if (group >= static_cast<int32_t>(numBlocks))
        Rf_error("block column group index out of range");
  }

  // linear and gp leaf priors designate leaf covariate columns, resolved
  // R-side to 1-based model matrix indices; every other leaf prior is the
  // constant leaf and carries nothing beyond leaf.scale/leaf.hyperprior.
  // gp priors add per-column lengthscales (NULL for the median-distance
  // heuristic; the R side validates and recycles) and the leaf-size cap.
  SEXP leafPriorExpr =
    PROTECT(Rf_getAttrib(modelExpr, Rf_install("leaf.prior")));
  bool isLinearPrior = !Rf_isNull(leafPriorExpr) &&
                       Rf_inherits(leafPriorExpr, "dbartsLinearPrior");
  bool isGPPrior = !Rf_isNull(leafPriorExpr) &&
                   Rf_inherits(leafPriorExpr, "dbartsGPPrior");
  if (isLinearPrior || isGPPrior) {
    SEXP columnsExpr =
      PROTECT(Rf_getAttrib(leafPriorExpr, Rf_install("columns")));
    if (!Rf_isInteger(columnsExpr) || Rf_xlength(columnsExpr) < 1)
      Rf_error("leaf prior columns must be resolved integer indices");
    R_xlen_t numColumns = Rf_xlength(columnsExpr);
    model.leafCovariateColumns.resize(static_cast<size_t>(numColumns));
    for (R_xlen_t j = 0; j < numColumns; ++j) {
      int column = INTEGER(columnsExpr)[j];
      if (column < 1 || static_cast<size_t>(column) > numPredictors)
        Rf_error("leaf prior column out of range");
      model.leafCovariateColumns[static_cast<size_t>(j)] =
        static_cast<size_t>(column - 1);
    }
    UNPROTECT(1);
  }
  if (isGPPrior) {
    model.gpLeaves = true;
    // a NULL slot arrives as S4's pseudo-NULL symbol, not R_NilValue, so
    // test positively for the resolved numeric vector
    SEXP lengthscaleExpr =
      PROTECT(Rf_getAttrib(leafPriorExpr, Rf_install("lengthscale")));
    if (Rf_isReal(lengthscaleExpr)) {
      if (static_cast<size_t>(Rf_xlength(lengthscaleExpr)) !=
          model.leafCovariateColumns.size())
        Rf_error("gp leaf prior lengthscales must be resolved per column");
      const double* lengthscales = REAL(lengthscaleExpr);
      for (size_t j = 0; j < model.leafCovariateColumns.size(); ++j)
        if (!(lengthscales[j] > 0.0))
          Rf_error("gp leaf prior lengthscales must be positive");
      model.gpLengthscales.assign(
        lengthscales, lengthscales + model.leafCovariateColumns.size());
    }
    SEXP maxLeafSizeExpr =
      PROTECT(Rf_getAttrib(leafPriorExpr, Rf_install("max.leaf.size")));
    int maxLeafSize = rc_getInt(
      maxLeafSizeExpr, "gp leaf prior maximum leaf size", RC_LENGTH | RC_EQ,
      rc_asRLength(1), RC_VALUE | RC_GEQ, 1, RC_END);
    model.gpMaxLeafSize = static_cast<size_t>(maxLeafSize);
    UNPROTECT(2);
  }

  SEXP priorExpr;
  PROTECT_INDEX priorIndex;
  PROTECT_WITH_INDEX(R_NilValue, &priorIndex);

  REPROTECT_SLOT(priorExpr, modelExpr, "tree.prior", priorIndex);
  REPROTECT_SLOT(slotExpr, priorExpr, "power", slotIndex);
  model.power = rc_getDouble(slotExpr, "tree prior power", RC_LENGTH | RC_EQ,
                             rc_asRLength(1), RC_VALUE | RC_GT, 0.0, RC_END);

  REPROTECT_SLOT(slotExpr, priorExpr, "base", slotIndex);
  model.base = rc_getDouble(slotExpr, "tree prior base", RC_LENGTH | RC_EQ,
                            rc_asRLength(1), RC_VALUE | RC_GT, 0.0,
                            RC_VALUE | RC_LT, 1.0, RC_END);

  REPROTECT_SLOT(slotExpr, priorExpr, "splitProbabilities", slotIndex);
  if (rc_getLength(slotExpr) == 0) {
    model.splitProbabilities = NULL;
  } else {
    model.splitProbabilities = REAL(slotExpr);
    if (rc_getLength(slotExpr) != numPredictors)
      Rf_error("length of split probabilities must equal number of "
               "predictors");
    double totalProbability = 0.0;
    for (size_t j = 0; j < numPredictors; ++j) {
      if (model.splitProbabilities[j] < 0.0)
        Rf_error("split probabilities must be non-negative");
      totalProbability += model.splitProbabilities[j];
    }
    if (std::fabs(totalProbability - 1.0) >= sumToOneTolerance)
      Rf_error("split probabilities must sum to 1.0");
  }

  REPROTECT_SLOT(priorExpr, modelExpr, "leaf.hyperprior", priorIndex);
  const char* classStr = CHAR(STRING_ELT(rc_getClass(priorExpr), 0));
  if (std::strcmp(classStr, "dbartsChiHyperprior") == 0) {
    model.updateK = true;
    model.kDf = rc_getDouble(
      Rf_getAttrib(priorExpr, Rf_install("degreesOfFreedom")),
      "degreesOfFreedom", RC_LENGTH | RC_EQ, rc_asRLength(1),
      RC_VALUE | RC_GT, 0.0, RC_END);
    // an infinite df puts all of k's prior mass at infinity
    if (!std::isfinite(model.kDf))
      Rf_error("'df' must be a single positive finite number; to hold k at a "
               "value, Inf included, give that number as k");
    model.kScale = rc_getDouble(
      Rf_getAttrib(priorExpr, Rf_install("scale")), "scale",
      RC_LENGTH | RC_EQ, rc_asRLength(1), RC_VALUE | RC_GT, 0.0, RC_END);
  } else if (std::strcmp(classStr, "dbartsFixedHyperprior") == 0) {
    model.k = rc_getDouble(Rf_getAttrib(priorExpr, Rf_install("k")), "k",
                           RC_LENGTH | RC_EQ, rc_asRLength(1),
                           RC_VALUE | RC_GT, 0.0, RC_END);
  } else {
    Rf_error("unsupported k prior type '%s'", classStr);
  }
  // a named sd rides the model as prior.scale beside a reference k, fixed or
  // the chi prior's scale; the quotient is the sd, exactly where the
  // reference is 2. An improper chi prior names none.
  if (!ISNAN(priorScale)) {
    model.namedSd = priorScale / (model.updateK ? model.kScale : model.k);
    if (!std::isfinite(model.namedSd) || model.namedSd <= 0.0)
      Rf_error("named prior scale requires a finite k or chi scale");
  }

  REPROTECT_SLOT(priorExpr, modelExpr, "resid.prior", priorIndex);
  classStr = CHAR(STRING_ELT(rc_getClass(priorExpr), 0));
  if (std::strcmp(classStr, "dbartsChiSqPrior") == 0) {
    model.sigmaDf = rc_getDouble(
      Rf_getAttrib(priorExpr, Rf_install("df")),
      "sigma prior degrees of freedom", RC_LENGTH | RC_EQ, rc_asRLength(1),
      RC_VALUE | RC_GT, 0.0, RC_END);
    // the scale below is Inf / Inf at an infinite df, and every draw NaN
    if (!std::isfinite(model.sigmaDf))
      Rf_error("'df' must be a single positive finite number; to hold sigma "
               "at a value, use fixed()");
    model.sigmaQuantile = rc_getDouble(
      Rf_getAttrib(priorExpr, Rf_install("quantile")), "sigma prior quantile",
      RC_LENGTH | RC_EQ, rc_asRLength(1), RC_VALUE | RC_GT, 0.0,
      RC_VALUE | RC_LT, 1.0, RC_END);
    model.sigmaRawScale =
      ext_quantileOfChiSquared(1.0 - model.sigmaQuantile, model.sigmaDf) /
      model.sigmaDf;
  } else if (std::strcmp(classStr, "dbartsFixedPrior") == 0) {
    model.sigmaIsFixed = true;
    model.fixedSigmaSq = rc_getDouble(
      Rf_getAttrib(priorExpr, Rf_install("value")),
      "residual variance prior fixed value", RC_LENGTH | RC_EQ,
      rc_asRLength(1), RC_VALUE | RC_GT, 0.0, RC_END);
  } else {
    Rf_error("unsupported residual variance prior type '%s'", classStr);
  }

  // Student-t residual df: an optional numeric model attribute (resid.df)
  // the R surface attaches; absent it stays NaN, Gaussian errors. Read raw
  // here - the family cross-check and sign policy live in
  // parseSamplerSpecification, once the family is known.
  SEXP residDfExpr = Rf_getAttrib(modelExpr, Rf_install("resid.df"));
  if (Rf_isReal(residDfExpr) && Rf_xlength(residDfExpr) == 1)
    model.residualDf = REAL(residDfExpr)[0];

  // the first mean forest's tree count, from its record; every creation path
  // of the R surface writes one
  SEXP forestsExpr = PROTECT(slotOrNull(modelExpr, "forests"));
  if (!Rf_isNewList(forestsExpr) || Rf_xlength(forestsExpr) == 0)
    Rf_error("the model records no forest; build it through dbarts() or "
             "dbartsSpec()");
  SEXP nTreesExpr = PROTECT(slotOrNull(VECTOR_ELT(forestsExpr, 0), "n.trees"));
  model.numTrees = static_cast<size_t>(
    rc_getInt(nTreesExpr, "number of trees", RC_LENGTH | RC_EQ,
              rc_asRLength(1), RC_VALUE | RC_GEQ, 1, RC_END));
  UNPROTECT(2);

  // the ordinal category count, NA on every other family, so every other
  // family parses unchanged
  SEXP categoriesExpr = PROTECT(slotOrNull(modelExpr, "n.categories"));
  if (Rf_isInteger(categoriesExpr) && Rf_xlength(categoriesExpr) == 1 &&
      INTEGER(categoriesExpr)[0] != NA_INTEGER &&
      INTEGER(categoriesExpr)[0] >= 2)
    model.numOrdinalCategories =
      static_cast<size_t>(INTEGER(categoriesExpr)[0]);
  UNPROTECT(1);

  // the count shape setting: its presence marks the count shape and its
  // value is the spec (positive fixes r, non-positive estimates it on the
  // grid); NA leaves a non-count response
  SEXP shapeExpr = slotOrNull(modelExpr, "shape");
  if (Rf_isReal(shapeExpr) && Rf_xlength(shapeExpr) == 1 &&
      !ISNAN(REAL(shapeExpr)[0])) {
    model.countResponse = true;
    model.shape = REAL(shapeExpr)[0];
  }

  // the weights' reading, resolved R-side; NA (the family's own) and a model
  // without the slot read as precision here
  SEXP weightsTypeExpr = slotOrNull(modelExpr, "weights.type");
  if (Rf_isString(weightsTypeExpr) && Rf_xlength(weightsTypeExpr) == 1 &&
      STRING_ELT(weightsTypeExpr, 0) != NA_STRING &&
      std::strcmp(CHAR(STRING_ELT(weightsTypeExpr, 0)), "frequency") == 0)
    model.weightsReading = bartcore::WeightsReading::frequency;

  UNPROTECT(3);
}

/// Reads DART's settings off the model's tree prior into \p dart - a, b,
/// rho (NA the allowed column count, stored as 0), alpha, update.alpha and
/// update.delay - and returns true, or returns false, reading nothing, where
/// the prior is not DART's. The one reader of them, at creation and at
/// $setModel.
bool parseDartSettings(bartcore::DartPrior& dart, SEXP modelExpr) {
  SEXP treePriorExpr =
    PROTECT(Rf_getAttrib(modelExpr, Rf_install("tree.prior")));
  if (!Rf_inherits(treePriorExpr, "dbartsDartPrior")) {
    UNPROTECT(1);
    return false;
  }
  dart.betaA = rc_getDouble(
    Rf_getAttrib(treePriorExpr, Rf_install("a")), "dart a",
    RC_LENGTH | RC_EQ, rc_asRLength(1), RC_VALUE | RC_GT, 0.0, RC_END);
  dart.betaB = rc_getDouble(
    Rf_getAttrib(treePriorExpr, Rf_install("b")), "dart b",
    RC_LENGTH | RC_EQ, rc_asRLength(1), RC_VALUE | RC_GT, 0.0, RC_END);
  if (!std::isfinite(dart.betaA))
    Rf_error("dart a must be finite");
  if (!std::isfinite(dart.betaB))
    Rf_error("dart b must be finite");
  double rho = REAL(Rf_getAttrib(treePriorExpr, Rf_install("rho")))[0];
  if (std::isinf(rho))
    Rf_error("dart rho must be finite");
  dart.rho = ISNAN(rho) ? 0.0 : rho;  // <= 0 means numPredictors
  dart.alpha = rc_getDouble(
    Rf_getAttrib(treePriorExpr, Rf_install("alpha")), "dart alpha",
    RC_LENGTH | RC_EQ, rc_asRLength(1), RC_VALUE | RC_GT, 0.0, RC_END);
  if (!std::isfinite(dart.alpha))
    Rf_error("dart alpha must be finite");
  dart.updateAlpha = rc_getBool(
    Rf_getAttrib(treePriorExpr, Rf_install("update.alpha")),
    "dart update.alpha", RC_LENGTH | RC_EQ, rc_asRLength(1), RC_NA | RC_NO,
    RC_END);
  dart.updateDelay = static_cast<size_t>(rc_getDouble(
    Rf_getAttrib(treePriorExpr, Rf_install("update.delay")),
    "dart update.delay", RC_LENGTH | RC_EQ, rc_asRLength(1),
    RC_VALUE | RC_GEQ, 0.0, RC_END));
  UNPROTECT(1);
  return true;
}

/// Whether two forests' settings differ in anything the variance forest
/// reads: the mixture and the window.
bool mixtureDiffers(const bartcore::MoveSettings& a,
                    const bartcore::MoveSettings& b) {
  return a.birthOrDeathProbability != b.birthOrDeathProbability ||
         a.swapProbability != b.swapProbability ||
         a.changeProbability != b.changeProbability ||
         a.perturbProbability != b.perturbProbability ||
         a.ruleGibbsProbability != b.ruleGibbsProbability ||
         a.birthProbability != b.birthProbability ||
         a.perturbWidth != b.perturbWidth;
}

const char* levelGibbsLabel(bartcore::LevelGibbsMode mode) {
  return mode == bartcore::LevelGibbsMode::automatic
    ? "auto"
    : (mode == bartcore::LevelGibbsMode::on ? "true" : "false");
}

void printForestMoves(const char* label, const bartcore::MoveSettings& s,
                      bool printsMode) {
  if (printsMode)
    ext_printf("\t%s: level fiber gibbs step: %s\n", label,
               levelGibbsLabel(s.levelGibbs));
  ext_printf(
    "\t%s: proposal probabilities: birth/death %.2f, swap %.2f, change %.2f, "
    "perturb %.2f, rule_gibbs %.2f; birth %.2f; perturb window %d\n",
    label, s.birthOrDeathProbability, s.swapProbability, s.changeProbability,
    s.perturbProbability, s.ruleGibbsProbability, s.birthProbability,
    static_cast<int>(s.perturbWidth));
}

// The creation-time verbose summary printed under control.verbose; the
// quantile and scale lines reduce at creation to expressions over the raw
// prior scale and the response range, used here directly. The move lines
// are forest 1's settings in force, then one line for each other forest,
// and the variance forest, whose settings differ from forest 1's.
void printInitialSummary(const ParsedControl& control,
                         const ParsedModel& model, const ParsedData& data,
                         const bartcore::SamplerBase& sampler,
                         const std::vector<bartcore::MoveSettings>& forests,
                         const bartcore::MoveSettings& variance) {
  if (model.responseIsBinary)
    ext_printf("\nRunning BART with binary y\n\n");
  else
    ext_printf("\nRunning BART with numeric y\n\n");

  ext_printf("number of trees: %lu\n",
             static_cast<unsigned long>(model.numTrees));
  ext_printf("number of chains: %lu, default number of threads %lu\n",
             static_cast<unsigned long>(control.numChains),
             static_cast<unsigned long>(control.numThreads));
  ext_printf("tree thinning rate: %u\n", control.treeThinningRate);

  ext_printf("Prior:\n");
  // a named sd rides a reference k of 2, so the lines name the sd, not the k
  bool sdNamed = std::isfinite(model.namedSd);
  if (!model.updateK) {
    if (sdNamed)
      ext_printf("\tsd prior fixed to %f\n", model.namedSd);
    else
      ext_printf("\tk prior fixed to %f\n", model.k);
  } else if (sdNamed) {
    ext_printf("\tprior on the sd: inverse chi with %f degrees of freedom and "
               "%f scale\n",
               model.kDf, model.namedSd);
  } else if (!std::isfinite(model.kScale)) {
    // chi(df, Inf), which invchi(df, 0) on the sd is
    ext_printf("\tprior on k: chi with %f degrees of freedom and infinite "
               "scale (improper; the same as invchi() on the sd with scale "
               "0)\n",
               model.kDf);
  } else {
    ext_printf("\tprior on k: chi with %f degrees of freedom and %f scale\n",
               model.kDf, model.kScale);
  }
  if (!model.responseIsBinary) {
    if (model.sigmaIsFixed) {
      // the fixed residual variance prior's summary line
      ext_printf("\tresidual variance prior fixed to %f\n",
                 model.fixedSigmaSq);
    } else {
      ext_printf("\tdegrees of freedom in sigma prior: %f\n", model.sigmaDf);
      ext_printf("\tquantile in sigma prior: %f\n", model.sigmaQuantile);
      double sigmaInternal = data.sigmaEstimate / sampler.fitScale();
      ext_printf("\tscale in sigma prior: %f\n",
                 sigmaInternal * sigmaInternal * model.sigmaRawScale);
    }
  }

  ext_printf("\tpower and base for tree prior: %f %f\n", model.power,
             model.base);
  // the forests sharing one total, the k above being theirs, each at the part
  // its creation set, which forests leaving the group do not change
  std::size_t numForests = sampler.shape().numForests, numSharers = 0;
  double share = 1.0;
  for (std::size_t f = 0; f < numForests; ++f) {
    double forestShare = sampler.forestCalibration(0, f).share;
    if (!std::isfinite(forestShare)) continue;
    ++numSharers;
    share = forestShare;
  }
  if (numSharers > 1 || share < 1.0) {
    ext_printf("\tforest%s sharing one prior total:", numSharers > 1 ? "s" : "");
    for (std::size_t f = 0; f < numForests; ++f)
      if (std::isfinite(sampler.forestCalibration(0, f).share))
        ext_printf(" %lu", static_cast<unsigned long>(f + 1));
    ext_printf(", %s1/%ld of its variance\n", numSharers > 1 ? "each " : "",
               std::lround(1.0 / share));
  }
  if (model.splitProbabilities != NULL) {
    ext_printf("\ttree split probabilities: %f",
               model.splitProbabilities[0]);
    size_t printLength = 5 < data.numPredictors ? 5 : data.numPredictors;
    for (size_t i = 1; i < printLength; ++i)
      ext_printf(", %f", model.splitProbabilities[i]);
    ext_printf("\n");
  }
  ext_printf("\tuse quantiles for rule cut points: %s\n",
             data.useQuantiles ? "true" : "false");
  const bartcore::MoveSettings& first = forests[0];
  ext_printf("\tlevel fiber gibbs step: %s\n",
             levelGibbsLabel(first.levelGibbs));
  ext_printf(
    "\tproposal probabilities: birth/death %.2f, swap %.2f, change %.2f, "
    "perturb %.2f, rule_gibbs %.2f; birth %.2f; perturb window %d\n",
    first.birthOrDeathProbability, first.swapProbability,
    first.changeProbability, first.perturbProbability,
    first.ruleGibbsProbability, first.birthProbability,
    static_cast<int>(first.perturbWidth));
  for (std::size_t f = 1; f < forests.size(); ++f)
    if (mixtureDiffers(forests[f], first) ||
        forests[f].levelGibbs != first.levelGibbs) {
      char label[32];
      std::snprintf(label, sizeof(label), "forest %lu",
                    static_cast<unsigned long>(f + 1));
      printForestMoves(label, forests[f], true);
    }
  if (sampler.shape().hasVarianceForest && mixtureDiffers(variance, first))
    printForestMoves("variance forest", variance, false);

  ext_printf("data:\n");
  ext_printf("\tnumber of training observations: %lu\n",
             static_cast<unsigned long>(data.numObservations));
  ext_printf("\tnumber of test observations: %lu\n",
             static_cast<unsigned long>(data.numTestObservations));
  ext_printf("\tnumber of explanatory variables: %lu\n",
             static_cast<unsigned long>(data.numPredictors));
  if (!model.responseIsBinary)
    ext_printf("\tinit sigma: %f, curr sigma: %f\n", data.sigmaEstimate,
               sampler.sigma(0));
  if (data.weights != NULL) ext_printf("\tusing observation weights\n");
  ext_printf("\n");

  const bartcore::ColumnStore& store(sampler.data());
  ext_printf("Cutoff rules c in x<=c vs x>c\n");
  ext_printf("Number of cutoffs: (var: number of possible c):\n");
  for (size_t j = 0; j < store.numPredictors; ++j) {
    // a categorical column has no cut grid; the count that bounds its rules
    // is its category count
    ext_printf("(%lu: %u) ", static_cast<unsigned long>(j + 1),
               store.splitsBySubset(j) ? store.categoryCounts[j]
                                       : store.numCuts[j]);
    if ((j + 1) % 5 == 0) ext_printf("\n");
  }
  ext_printf("\n");
  if (control.printCutoffs > 0) {
    ext_printf("cutoffs:\n");
    for (size_t j = 0; j < store.numPredictors; ++j) {
      if (store.splitsBySubset(j)) continue;
      ext_printf("x(%lu) cutoffs: ", static_cast<unsigned long>(j + 1));
      // numCuts is unsigned and every index below is taken relative to the
      // last cut, so a column carrying none prints nothing rather than wraps
      if (store.numCuts[j] == 0) {
        ext_printf("\n");
        continue;
      }

      size_t k;
      for (k = 0;
           k < store.numCuts[j] - 1 && k < control.printCutoffs - 1;
           ++k) {
        ext_printf("%f", store.cutPoints[j][k]);
        if ((k + 1) % 5 == 0) ext_printf("\n\t");
      }
      if (k > 2 && k == control.printCutoffs && k < store.numCuts[j] - 1)
        ext_printf("...");

      ext_printf("%f", store.cutPoints[j][store.numCuts[j] - 1]);
      ext_printf("\n");
    }
  }

  if (data.offset != NULL ||
      (data.numTestObservations > 0 && data.testOffset != NULL)) {
    ext_printf("offsets:\n");

    if (data.offset != NULL) {
      ext_printf("\treg : %.2f", data.offset[0]);
      for (size_t i = 1;
           i < (5 < data.numObservations ? 5 : data.numObservations); ++i)
        ext_printf(" %.2f", data.offset[i]);
      ext_printf("\n");
    }
    if (data.numTestObservations > 0 && data.testOffset != NULL) {
      ext_printf("\ttest: %.2f", data.testOffset[0]);
      for (size_t i = 1;
           i < (5 < data.numTestObservations ? 5 : data.numTestObservations);
           ++i)
        ext_printf(" %.2f", data.testOffset[i]);
      ext_printf("\n");
    }
  }
}

// family selects the response model, keyed on the response shape. For a binary
// response: "" or "probit" give the standard probit latents, "logistic" the
// Polya-Gamma sampler. For a K-level ordinal response (control's category
// count): "" or "ordinal" give the cumulative probit. For a continuous
// response: "" or "gaussian" fits ordinary BART, "aft" the log-normal survival
// model (censored latents via the data object's status). Each shape refuses
// the others' family names by name.
bartcore::ResponseFamily resolveFamily(const ParsedModel& model,
                                       const char* familyName) {
  if (model.responseIsBinary) {
    if (std::strcmp(familyName, "logistic") == 0)
      return bartcore::ResponseFamily::logistic;
    if (familyName[0] == '\0' || std::strcmp(familyName, "probit") == 0)
      return bartcore::ResponseFamily::probit;
    Rf_error("unrecognized response family for a binary response");
  }
  // ordinal is the K-level categorical shape: the cumulative probit is the
  // only family defined on it
  if (model.numOrdinalCategories >= 2) {
    if (familyName[0] == '\0' || std::strcmp(familyName, "ordinal") == 0)
      return bartcore::ResponseFamily::ordinal;
    Rf_error("an ordinal (K-level) response supports only family \"ordinal\"");
  }
  // nbinom is the count shape: the negative binomial is the only family
  // defined on it
  if (model.countResponse) {
    if (familyName[0] == '\0' || std::strcmp(familyName, "nbinom") == 0)
      return bartcore::ResponseFamily::nbinom;
    Rf_error("a count response supports only family \"nbinom\"");
  }
  // continuous shape: "ordinal" needs the ordered categorical response above
  if (std::strcmp(familyName, "ordinal") == 0)
    Rf_error("family \"ordinal\" requires an ordered categorical response");
  // "nbinom" needs the count response (a non-negative integer y the R surface
  // marks) above
  if (std::strcmp(familyName, "nbinom") == 0)
    Rf_error("family \"nbinom\" requires a non-negative integer (count) response");
  // aft fits a continuous response (log survival times) with truncated latents
  // for right-censored observations; the status arrives on the data object
  if (std::strcmp(familyName, "aft") == 0)
    return bartcore::ResponseFamily::aft;
  if (familyName[0] != '\0' && std::strcmp(familyName, "gaussian") != 0)
    Rf_error("response families other than gaussian and aft require a binary "
             "response");
  return bartcore::ResponseFamily::gaussian;
}

// Column j's dense slice of a parsed view, in whichever channel holds it: the
// plain matrix's own column, the block column the source map names, or the
// int32 codes a host handed over as integers. Empty for a CSC-backed column
// (coded by its container, nothing contiguous to scan) and for a view with no
// values at all. The sweep below reads it a cell at a time, so a coded column
// is scanned where it lies rather than widened into a block first - which is
// the block the code channel exists not to build.
bartcore::DenseColumnValues rawViewColumn(
    const bartcore::PredictorSource& view, size_t j) {
  return view.denseColumn(j);
}

// The two refusal texts the categorical entrances share - the training side
// reporting representability, the test side membership in the training levels.
// The dense entrances have always spelled them this way and the CSC views
// reuse them, so a refusal reads the same wherever it fires.
const char* const categoricalTrainingMessage =
  "categorical predictors must hold integer category codes in [0, 65535)";
const char* const orderedFactorTrainingMessage =
  "ordered factor predictors must hold integer level codes in [0, 65534)";
const char* const categoricalTestMessage =
  "categorical test predictors must hold existing category codes";
const char* const orderedFactorTestMessage =
  "ordered factor test predictors must hold existing level codes";

// The stored codes of a CSC-backed column of a parsed container, found through
// its engine-convention source (the complement of a sparse column's position).
struct ParsedCscCodes {
  const double* values = NULL;
  size_t numValues = 0;
};

ParsedCscCodes parsedCscCodes(const int* columnPointers, const double* values,
                              std::int32_t source) {
  size_t k = static_cast<size_t>(~source);
  size_t begin = static_cast<size_t>(columnPointers[k]);
  return { values + begin,
           static_cast<size_t>(columnPointers[k + 1]) - begin };
}

// Refuse a level count past what the column's kind can hold. The ceilings are
// the store's own, read from it rather than restated, so the bridge fires with
// a message wherever the build would answer a bare refusal status - a declared
// count is the one channel that reaches the store without passing the code
// sweep below, and a sparse container declares one for every factor column.
void refuseLevelCountPastCeiling(bartcore::ColumnKind kind, double count) {
  std::uint32_t ceiling = bartcore::maxLevelsForKind(kind);
  if (count <= static_cast<double>(ceiling)) return;
  if (kind == bartcore::ColumnKind::categorical)
    Rf_error("a categorical predictor supports at most %u levels",
             static_cast<unsigned int>(ceiling));
  Rf_error("an ordered factor predictor supports at most %u levels",
           static_cast<unsigned int>(ceiling));
}

// Refuse any code outside [0, bound): a code must be integral, and only the
// reserved missing value is exempt. Cold path shared by every categorical
// entrance, so it takes the caller's refusal text rather than deciding one.
// Either channel: a double cell is read as it lies and an int32 one widens a
// cell at a time, where integrality is free and the missing marker is the
// channel's own rather than a NaN.
void refuseInvalidCategoryCodes(bartcore::DenseColumnValues values,
                                size_t numValues, double bound,
                                const char* message) {
  for (size_t i = 0; i < numValues; ++i) {
    double value = values.at(i);
    if (bartcore::isNA(value)) continue;  // the reserved missing category
    if (value < 0.0 || value >= bound || value != std::floor(value))
      Rf_error("%s", message);
  }
}

// Column j's host-declared level count, or 0 where nothing declares one.
double declaredCategoryCount(const ParsedData& data, size_t j) {
  return data.categoryCounts.empty()
    ? 0.0 : static_cast<double>(data.categoryCounts[j]);
}

// The category count column j's test codes must fall under, keyed on the view
// the TRAINING side presents rather than on its storage kind: the K its host
// declared - the container's for a CSC-backed column, the factor.levels table's
// for a dense one - but never below the max + 1 its own codes reach. Mirrors
// buildCutsForColumn (data.hpp) exactly, so the bound is the numCuts the store
// is about to hold.
double trainingCategoryBound(const ParsedData& data, size_t j) {
  double declared = declaredCategoryCount(data, j);
  if (data.predictors.sourceOf(j) < 0) return declared;
  bartcore::DenseColumnValues column = rawViewColumn(data.predictors, j);
  double maxValue = -1.0;
  for (size_t i = 0; i < data.numObservations; ++i) {
    double value = column.at(i);
    if (!bartcore::isNA(value) && value > maxValue) maxValue = value;
  }
  double inferred = maxValue < 0.0 ? 0.0 : maxValue + 1.0;
  return declared > inferred ? declared : inferred;
}

// Bound every level code the creation parse is about to ingest, over BOTH
// factor kinds: the store's own count arm casts a factor column's observed
// maximum to an unsigned level count whichever kind it is, so a value outside
// the code range must be refused before it reaches that cast. Runs before the
// store exists, so the training-side count is reconstructed rather than read
// off categoryCounts: a CSC-backed training column's stored codes must lie in
// its declared K (its container always declares one), and a dense one's in its
// own declared K where its host supplied a level table, else need only be
// representable (the count is then inferred from them). Each test view is then
// bounded by that count - the x.test matrix, a container's dense slice, a
// container's CSC slice, or the reference code its implicit rows read - for a
// factor column of EITHER kind: a column the caller declared a factor is a
// factor on both sides of the fit, so a test value that is not an existing
// level code is refused rather than quantized onto the nearest boundary (a
// caller wanting a value between two levels has the numeric column, where it
// is unambiguous). An unbounded training code would mis-bin, shift past a
// tree's category mask, or over-read a pooled bitmap.
void validateCategoricalPredictors(const ParsedData& data) {
  for (size_t j = 0; j < data.numPredictors; ++j) {
    if (data.columnTypes[j] == bartcore::ColumnKind::numeric) continue;
    bool categorical =
      data.columnTypes[j] == bartcore::ColumnKind::categorical;
    const char* message = categorical ? categoricalTrainingMessage
                                      : orderedFactorTrainingMessage;
    // a declared level table bounds the column outright; without one its own
    // codes fix the count, so they need only fall under the kind's ceiling -
    // the count they induce is the largest of them plus one
    double declared = declaredCategoryCount(data, j);
    refuseLevelCountPastCeiling(data.columnTypes[j], declared);
    double bound = declared > 0.0
      ? declared
      : static_cast<double>(bartcore::maxLevelsForKind(data.columnTypes[j]));
    if (data.predictors.sourceOf(j) < 0) {
      // a CSC-backed column stores only its non-reference codes; those must lie
      // in the K its container declared - the count the store will take - as
      // parseData already required of its reference code
      ParsedCscCodes stored = parsedCscCodes(data.predictors.cscColumnPointers,
                                             data.predictors.cscValues,
                                             data.predictors.sourceOf(j));
      refuseInvalidCategoryCodes(stored.values, stored.numValues, bound,
                                 message);
      continue;
    }
    refuseInvalidCategoryCodes(rawViewColumn(data.predictors, j),
                               data.numObservations, bound, message);
  }
  if (!data.anyFactor || data.numTestObservations == 0) return;
  for (size_t j = 0; j < data.numPredictors; ++j) {
    if (data.columnTypes[j] == bartcore::ColumnKind::numeric) continue;
    const char* testMessage =
      data.columnTypes[j] == bartcore::ColumnKind::categorical
        ? categoricalTestMessage : orderedFactorTestMessage;
    double bound = trainingCategoryBound(data, j);
    if (data.testPredictors.sourceOf(j) < 0) {
      ParsedCscCodes stored = parsedCscCodes(
        data.testPredictors.cscColumnPointers, data.testPredictors.cscValues,
        data.testPredictors.sourceOf(j));
      refuseInvalidCategoryCodes(stored.values, stored.numValues, bound,
                                 testMessage);
      double reference =
        static_cast<double>(data.testPredictors.referenceCodeOf(j));
      refuseInvalidCategoryCodes(&reference, 1, bound, testMessage);
      continue;
    }
    bartcore::DenseColumnValues testColumn =
      rawViewColumn(data.testPredictors, j);
    if (!testColumn.isPresent()) continue;  // no test view of this column
    refuseInvalidCategoryCodes(testColumn, data.numTestObservations, bound,
                               testMessage);
  }
}

/// The grids a data object records, for a creation build or a data handle's
/// build to take in place of deriving them; none where it records none.
bartcore::SuppliedCutGrid suppliedCutGridOf(const ParsedData& data) {
  bartcore::SuppliedCutGrid supplied;
  if (!data.suppliedCutPoints.empty()) {
    supplied.points = &data.suppliedCutPoints;
    supplied.mass = &data.suppliedCutMass;
  }
  return supplied;
}

bartcore::SamplerOptions optionsFromParsed(const ParsedControl& control,
                                           const ParsedModel& model,
                                           const ParsedData& data,
                                           SEXP modelExpr, bool sigmaIsFixed) {
  bartcore::SamplerOptions options;
  options.numTrees = model.numTrees;
  options.sigmaIsFixed = sigmaIsFixed;
  // the gaussian construction path reads this: finite selects Student-t
  // errors, NaN keeps Gaussian errors
  options.residualDf = model.residualDf;
  // ordinal construction reads this: K >= 2 selects OrdinalResponse with a
  // K-1 threshold vector, 0 leaves a non-ordinal response
  options.numCategories = model.numOrdinalCategories;
  // nbinom construction reads this: a positive value fixes the shape r,
  // a non-positive value estimates it on the grid; NaN (a non-count
  // response) is ignored
  options.shape = model.shape;
  options.weightsReading = model.weightsReading;
  options.k = model.k;
  options.nodeScale = model.nodeScale;
  // NA_REAL is a NaN, so the engine's isfinite test reads "unnamed" from it
  options.namedSd = model.namedSd;
  options.base = model.base;
  options.power = model.power;
  options.birthOrDeathProbability = model.birthOrDeathProbability;
  options.swapProbability = model.swapProbability;
  options.changeProbability = model.changeProbability;
  options.perturbProbability = model.perturbProbability;
  options.perturbWidth = model.perturbWidth;
  options.ruleGibbsProbability = model.ruleGibbsProbability;
  options.birthProbability = model.birthProbability;
  options.maxNumCutsPerVariable = data.maxNumCuts.data(); // copied at build
  options.useQuantiles = data.useQuantiles;
  options.levelGibbs = control.levelGibbs;
  options.rescaleTrees = control.rescaleTrees;
  options.freshLatentsAfterChange = control.freshLatentsAfterChange;
  options.categoricalExhaustiveCap = control.categoricalExhaustiveCap;
  options.testFitParallelCutoff = control.testFitParallelCutoff;
  options.predictParallelCutoff = control.predictParallelCutoff;
  options.sparseDensityThreshold = control.sparseDensityThreshold;
  // one borrowed view carries the storage and the typing channel (types,
  // declared level counts, CSC reference codes); consumed at build
  options.predictors = data.predictors;
  options.missingSeen = data.missingSeen.empty()
    ? NULL : data.missingSeen.data();  // consumed at construction
  // consumed by a creation build; a sampler over a data handle's store builds
  // none, the store having taken the grid at its own build
  options.suppliedCutGrid = suppliedCutGridOf(data);
  options.splitProbabilities = model.splitProbabilities; // copied by ctor
  options.monotoneDirections = model.monotoneDirections.empty()
    ? NULL : model.monotoneDirections.data();  // consumed at construction
  options.monotonePrior = model.monotonePrior;
  options.leafCovariateColumns = model.leafCovariateColumns.empty()
    ? NULL : model.leafCovariateColumns.data();  // consumed at construction
  options.numLeafCovariates = model.leafCovariateColumns.size();
  options.gpLeaves = model.gpLeaves;
  options.gpLengthscales = model.gpLengthscales.empty()
    ? NULL : model.gpLengthscales.data();  // consumed at construction
  options.gpMaxLeafSize = model.gpMaxLeafSize;
  // a recorded standardization, one value per leaf covariate, consumed at
  // construction; the R surface holds it to the leaf first
  // (checkDerivedRecord), so this refusal is the backstop
  if (!data.suppliedLeafCenters.empty()) {
    if (data.suppliedLeafCenters.size() != model.leafCovariateColumns.size())
      Rf_error("the data's 'standardization' record gives %d leaf covariates "
               "and the leaves take %d",
               static_cast<int>(data.suppliedLeafCenters.size()),
               static_cast<int>(model.leafCovariateColumns.size()));
    options.suppliedStandardization.centers = data.suppliedLeafCenters.data();
    options.suppliedStandardization.scales = data.suppliedLeafScales.data();
    if (!data.suppliedLeafLengthscales.empty())
      options.suppliedStandardization.lengthscales =
        data.suppliedLeafLengthscales.data();
  }

  // the single forest's column restriction, consumed at construction
  options.forestColumns = model.forestColumns.empty()
    ? NULL : model.forestColumns.data();
  options.numForestColumns = model.forestColumns.size();

  // per-forest interaction constraint (single-forest path): the resolved max
  // order and flat 0-based forbidden-pair stream, consumed at construction
  options.interactionMaxOrder = model.interactionMaxOrder;
  options.interactionForbiddenPairs = model.interactionForbiddenPairs.empty()
    ? NULL : model.interactionForbiddenPairs.data();
  options.interactionNumForbiddenPairs =
    model.interactionForbiddenPairs.size() / 2;

  // per-forest block-additive constraint (per-tree column grouping, single-forest path): the
  // per-column group and per-group tree capacity, consumed at construction. The
  // capacity must sum to the tree count (the R surface guarantees it; a defensive
  // backstop here since a mismatch would misassign trees to groups).
  if (!model.blockTreeCounts.empty()) {
    size_t sum = 0;
    for (size_t c : model.blockTreeCounts) sum += c;
    if (sum != options.numTrees)
      Rf_error("block tree counts must sum to the number of trees");
    options.numBlocks = model.blockTreeCounts.size();
    options.blockOfColumn = model.blockOfColumn.data();
    options.blockTreeCounts = model.blockTreeCounts.data();
  }

  // the generic slot parse above reads the CGM structure a DART prior
  // contains; the Dirichlet configuration comes off the R object directly
  options.useDart = parseDartSettings(options.dart, modelExpr);
  options.updateK = model.updateK;
  options.kHyperprior.degreesOfFreedom = model.kDf;
  options.kHyperprior.scale = model.kScale;
  options.numChains = control.numChains;
  options.numThreads = control.numThreads;
  options.numThin = control.treeThinningRate;
  options.keepTrees = control.keepTrees;
  options.numSamplesToStore = control.defaultNumSamples;
  options.verbose = control.verbose;
  options.printEvery = control.printEvery;
  // the gaussian constant-leaf gate is enforced at each sampler-construction
  // site (this parse cannot see the family/leaf); the factory mints the fp32
  // instantiation only when this flag survives that gate
  options.fp32Residual = control.fp32Residual;

  return options;
}

// Runs a sampler factory with its C++ exceptions raised as an R error that
// names the step: a tree store sized from a huge sample count, or any other
// allocation the build makes, throws std::bad_alloc. The factory leaves
// nothing behind, and the chain generators it borrowed belong to the caller's
// closure, which frees them on the raise.
template <typename Factory>
std::unique_ptr<bartcore::SamplerBase> createSamplerOrRaise(Factory&& factory) {
  std::unique_ptr<bartcore::SamplerBase> sampler;
  bartcore_bridge::CapturedError error;
  captureExceptions(error, [&]() { sampler = factory(); });
  if (error.failed) Rf_error("sampler creation failed: %s", error.message);
  return sampler;
}

/// A Mersenne Twister's seed from one number of R's stream, whatever kind R's
/// generator is; the caller brackets it with GetRNGstate and PutRNGstate.
static std::uint_least32_t drawTwisterSeed() {
  return static_cast<std::uint_least32_t>(unif_rand() * 4294967295.0);
}

// Every chain gets its own Mersenne twister, so worker threads never touch
// the R API and results do not depend on the thread count. A control rngSeed
// makes results reproducible without R's stream: it seeds a dedicated
// generator that hands each chain its seed, so a single-chain run with seed
// S reproduces chain 0 of any multi-chain run with seed S. Without one,
// chain seeds are drawn from R's stream, so a set.seed() beforehand
// suffices; sampling itself never advances R's stream. Fills \p rngs, which
// must be a closure-owned capture: the raise on a failed generator frees the
// ones already made through it.
void createChainRngs(bartcore_bridge::ChainRngs& rngs,
                     const ParsedControl& control, size_t numChains) {
  bool haveSeed = control.haveRngSeed;
  // R's stream is read and written back before anything is owned: GetRNGstate
  // raises on a malformed .Random.seed and PutRNGstate on a locked one, and
  // either raise would leak the generators below. The seeds are R's memory,
  // freed on a raise as on the return.
  std::uint_least32_t* streamSeeds = NULL;
  if (!haveSeed) {
    streamSeeds = reinterpret_cast<std::uint_least32_t*>(
      R_alloc(numChains, sizeof(std::uint_least32_t)));
    GetRNGstate();
    for (size_t c = 0; c < numChains; ++c) streamSeeds[c] = drawTwisterSeed();
    PutRNGstate();
  }
  rngs = bartcore_bridge::ChainRngs(numChains);
  bool rngFailed = false;
  if (haveSeed) {
    ext_rng* seedGenerator =
      ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    rngFailed = seedGenerator == NULL ||
      ext_rng_setSeed(seedGenerator, control.rngSeed) != 0;
    for (size_t c = 0; c < numChains && !rngFailed; ++c) {
      rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      rngFailed = rngs[c] == NULL ||
        ext_rng_setSeed(rngs[c], static_cast<std::uint_least32_t>(
          ext_rng_simulateUnsignedIntegerUniformInRange(
            seedGenerator, 0, static_cast<std::uint_least32_t>(-1)))) != 0;
    }
    if (seedGenerator != NULL) ext_rng_destroy(seedGenerator);
  } else {
    for (size_t c = 0; c < numChains && !rngFailed; ++c) {
      rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      rngFailed = rngs[c] == NULL ||
        ext_rng_setSeed(rngs[c], streamSeeds[c]) != 0;
    }
  }
  if (rngFailed) Rf_error("could not allocate rng");
}

// The shape and support both survival entries state, creation's and the live
// setter's: a real vector of length n whose every element is 0 or 1 (NaN fails
// both tests, so it refuses too). Returns the borrowed values.
const double* validateSurvivalStatus(SEXP statusExpr, size_t numObservations) {
  if (!Rf_isReal(statusExpr) ||
      static_cast<size_t>(Rf_xlength(statusExpr)) != numObservations)
    Rf_error("survival status must be a numeric vector of length equal to the "
             "number of observations");
  const double* raw = REAL(statusExpr);
  for (size_t i = 0; i < numObservations; ++i)
    if (raw[i] != 0.0 && raw[i] != 1.0)
      Rf_error("survival status must be 0 (censored) or 1 (event)");
  return raw;
}

// AFT survival status arrives on the data object's status slot alongside the
// log-time response (the y creation argument): a per-observation numeric
// vector, 1 for an uncensored event, 0 for a right-censored observation. Only
// full creation reads it, and only for family aft. status outlives the options
// borrow: the response copies it during construction. The public surface sets
// the slot from a Surv or (time, status) ingest.
void applySurvivalStatus(SEXP dataExpr, size_t numObservations,
                         bartcore::ResponseFamily family,
                         bartcore::SamplerOptions& options,
                         std::vector<double>& status) {
  SEXP statusExpr = slotOrNull(dataExpr, "status");
  if (family != bartcore::ResponseFamily::aft) {
    if (!Rf_isNull(statusExpr))
      Rf_error("survival status supplied for a non-aft response family");
    return;
  }
  if (Rf_isNull(statusExpr))
    Rf_error("aft (survival) models require a status vector");
  const double* raw = validateSurvivalStatus(statusExpr, numObservations);
  status.assign(raw, raw + numObservations);
  options.survivalStatus = status.data();
}

// The heteroscedastic variance forest arrives on the model's variance record:
// the tree count, the tree-structure prior (base/power), and optional 1-based
// column indices (the `variance = ~ subset` selector; null spans all mean
// predictors). NULL leaves the fit homoscedastic. There is no family test
// here: the factory refuses the combination outside the gaussian and aft
// families, and outside the plain constant leaf, and the R surface mirrors
// that refusal. columns outlives the options borrow (captured by value in
// createHolder's lambda).
void applyVarianceRecord(SEXP modelExpr, size_t numPredictors,
                         bartcore::SamplerOptions& options,
                         std::vector<std::size_t>& columns) {
  SEXP varExpr = PROTECT(slotOrNull(modelExpr, "variance"));
  if (Rf_isNull(varExpr)) {
    UNPROTECT(1);
    return;
  }

  SEXP nTreesExpr = PROTECT(slotOrNull(varExpr, "n.trees"));
  SEXP baseExpr = PROTECT(slotOrNull(varExpr, "base"));
  SEXP powerExpr = PROTECT(slotOrNull(varExpr, "power"));
  SEXP columnsExpr = PROTECT(slotOrNull(varExpr, "columns"));
  if (!Rf_isInteger(nTreesExpr) || Rf_xlength(nTreesExpr) != 1 ||
      !Rf_isReal(baseExpr) || Rf_xlength(baseExpr) != 1 ||
      !Rf_isReal(powerExpr) || Rf_xlength(powerExpr) != 1)
    Rf_error("malformed variance forest specification");

  int numTrees = INTEGER(nTreesExpr)[0];
  if (numTrees < 1) Rf_error("variance n.trees must be a positive integer");
  double base = REAL(baseExpr)[0], power = REAL(powerExpr)[0];
  if (!(base > 0.0 && base < 1.0)) Rf_error("variance base must be in (0, 1)");
  if (!(power > 0.0)) Rf_error("variance power must be positive");
  options.numVarianceTrees = static_cast<size_t>(numTrees);
  options.varianceBase = base;
  options.variancePower = power;

  if (!Rf_isNull(columnsExpr)) {
    if (!Rf_isInteger(columnsExpr))
      Rf_error("variance columns must be resolved integer indices");
    R_xlen_t numColumns = Rf_xlength(columnsExpr);
    columns.resize(static_cast<size_t>(numColumns));
    for (R_xlen_t j = 0; j < numColumns; ++j) {
      int column = INTEGER(columnsExpr)[j];
      if (column < 1 || static_cast<size_t>(column) > numPredictors)
        Rf_error("variance column index out of range");
      columns[static_cast<size_t>(j)] = static_cast<size_t>(column - 1);
    }
    options.varianceForestColumns = columns.data();
    options.numVarianceForestColumns = columns.size();
  }
  UNPROTECT(5);
}

// Read a resolved interactions() list (the resolveInteractions output: a
// max.order scalar and a 2 x k integer matrix of 0-based forbidden pairs) into
// one forest's spec. A NULL list leaves the forest unconstrained. The pair
// stream is appended to `storage` (which must outlive the sampler build and be
// distinct per forest, so the borrowed pointer stays stable) and borrowed by
// the spec.
void applyForestInteractions(SEXP listExpr, size_t numPredictors,
                             bartcore::ForestStructureSpec& spec,
                             std::vector<size_t>& storage) {
  if (Rf_isNull(listExpr)) return;
  SEXP maxOrderExpr = rc_getListElement(listExpr, "max.order");
  if (!Rf_isNull(maxOrderExpr) && Rf_xlength(maxOrderExpr) == 1) {
    int order = Rf_asInteger(maxOrderExpr);
    if (order > 0) spec.interactionMaxOrder = static_cast<size_t>(order);
  }
  SEXP forbiddenExpr = rc_getListElement(listExpr, "forbidden");
  if (!Rf_isNull(forbiddenExpr) && Rf_xlength(forbiddenExpr) > 0) {
    if (!Rf_isInteger(forbiddenExpr))
      Rf_error("forest interaction forbidden pairs must be resolved integers");
    R_xlen_t numEntries = Rf_xlength(forbiddenExpr);
    if (numEntries % 2 != 0)
      Rf_error("forest interaction forbidden pairs must come in (a, b) pairs");
    const int* forbidden = INTEGER(forbiddenExpr);
    storage.resize(static_cast<size_t>(numEntries));
    for (R_xlen_t j = 0; j < numEntries; ++j) {
      if (forbidden[j] < 0 || static_cast<size_t>(forbidden[j]) >= numPredictors)
        Rf_error("forest interaction forbidden pair column out of range");
      storage[static_cast<size_t>(j)] = static_cast<size_t>(forbidden[j]);
    }
    spec.interactionForbiddenPairs = storage.data();
    spec.interactionNumForbiddenPairs = storage.size() / 2;
  }
}

// Read a resolved blocks() list (the resolveBlocks output: a per-column 0-based
// group index and a per-group tree capacity) into one forest's spec. A NULL
// list leaves the forest unrestricted. The group and capacity buffers are stored
// in `groupStore` / `countStore` (distinct per forest, outliving the sampler
// build) and borrowed by the spec. The capacity must sum to the forest's tree
// count (the R surface guarantees it; a defensive backstop here).
void applyForestBlocks(SEXP listExpr, size_t numPredictors, size_t numTrees,
                       bartcore::ForestStructureSpec& spec,
                       std::vector<std::int32_t>& groupStore,
                       std::vector<size_t>& countStore) {
  if (Rf_isNull(listExpr)) return;
  SEXP groupExpr = rc_getListElement(listExpr, "block.of.column");
  SEXP countExpr = rc_getListElement(listExpr, "block.tree.counts");
  if (Rf_isNull(groupExpr) || Rf_isNull(countExpr)) return;
  if (!Rf_isInteger(groupExpr) || !Rf_isInteger(countExpr))
    Rf_error("forest block spec must hold resolved integers");
  if (static_cast<size_t>(Rf_xlength(groupExpr)) != numPredictors)
    Rf_error("forest block column groups must have one entry per predictor");
  R_xlen_t numBlocks = Rf_xlength(countExpr);
  const int* counts = INTEGER(countExpr);
  size_t sum = 0;
  countStore.resize(static_cast<size_t>(numBlocks));
  for (R_xlen_t g = 0; g < numBlocks; ++g) {
    if (counts[g] <= 0) Rf_error("forest block tree counts must be positive");
    countStore[static_cast<size_t>(g)] = static_cast<size_t>(counts[g]);
    sum += static_cast<size_t>(counts[g]);
  }
  if (sum != numTrees)
    Rf_error("forest block tree counts must sum to the forest's tree count");
  const int* groups = INTEGER(groupExpr);
  groupStore.assign(groups, groups + numPredictors);
  for (int32_t group : groupStore)
    if (group >= static_cast<int32_t>(numBlocks))
      Rf_error("forest block column group index out of range");
  spec.numBlocks = static_cast<size_t>(numBlocks);
  spec.blockOfColumn = groupStore.data();
  spec.blockTreeCounts = countStore.data();
}

/// Backing storage for the pointers an AmplitudeSpec borrows: each forest's
/// column subset, its forbidden-interaction pair stream, and its block
/// partition. One instance per sampler build, outliving it. RAGGED - one entry
/// per forest of the spec, so nothing is keyed on bcf's two.
struct AmplitudeSpecStorage {
  std::vector<std::vector<size_t>> columns, pairs, blockCounts;
  std::vector<std::vector<std::int32_t>> blockGroups;
  // the per-forest bases, transposed from R's column-major into the engine's
  // row-major contract; borrowed by the spec until the chains copy them
  std::vector<std::vector<double>> bases;
};

// Fill the K-length forest spec from the model's forest records. The FIRST
// forest takes its tree count and structure prior from the model, since the
// fit's own tree prior is its declaration; every forest takes the rest from
// its own record - tree count, base, power and the amplitude update flag.
// What a forest states of its size is not here: applyForestStatements reads
// it. Each record's vars/interactions()/blocks() are optional.
void applyAmplitudeSpec(SEXP recordsExpr, const ParsedModel& model,
                        size_t numTrees, size_t numPredictors,
                        bartcore::AmplitudeSpec& spec,
                        AmplitudeSpecStorage& storage) {
  size_t numForests = static_cast<size_t>(Rf_xlength(recordsExpr));
  spec.forests.assign(numForests, bartcore::ForestSpec{});
  storage.columns.resize(numForests);
  storage.pairs.resize(numForests);
  storage.blockCounts.resize(numForests);
  storage.blockGroups.resize(numForests);

  for (size_t f = 0; f < numForests; ++f) {
    SEXP recordExpr = VECTOR_ELT(recordsExpr, static_cast<R_xlen_t>(f));
    SEXP countExpr = PROTECT(slotOrNull(recordExpr, "n.trees"));
    SEXP baseExpr = PROTECT(slotOrNull(recordExpr, "base"));
    SEXP powerExpr = PROTECT(slotOrNull(recordExpr, "power"));
    SEXP heldExpr = PROTECT(slotOrNull(recordExpr, "held.amplitude"));
    if (!Rf_isInteger(countExpr) || Rf_xlength(countExpr) != 1 ||
        INTEGER(countExpr)[0] < 1 || !Rf_isReal(baseExpr) ||
        Rf_xlength(baseExpr) != 1 || !Rf_isReal(powerExpr) ||
        Rf_xlength(powerExpr) != 1 || !Rf_isLogical(heldExpr) ||
        Rf_xlength(heldExpr) != 1)
      Rf_error("each forest record must hold a tree count, a base, a power "
               "and whether its coefficient is held");
    bartcore::ForestSpec& forest = spec.forests[f];
    // leaf scales come from the calibration map, not the host model
    forest.forest.numTrees =
      f == 0 ? numTrees : static_cast<size_t>(INTEGER(countExpr)[0]);
    forest.forest.base = f == 0 ? model.base : REAL(baseExpr)[0];
    forest.forest.power = f == 0 ? model.power : REAL(powerExpr)[0];
    forest.updateAmplitude = LOGICAL(heldExpr)[0] != TRUE;
    UNPROTECT(4);
    // Every forest is built with the control's mixture and window; a forest
    // stating its own takes it from the move install after creation
    // (resolveMoveSettings). Carried here because the K-forest chain builds
    // each forest from its own spec and never reads the options' mixture, so
    // a mixture left unset would silently stand at the ForestStructureSpec
    // defaults - which are the model's own defaults, so a defaulted fit is
    // bitwise unchanged. An all-zero mixture freezes that forest's structure,
    // the sweep reading the frozen flag per forest.
    forest.forest.birthOrDeathProbability = model.birthOrDeathProbability;
    forest.forest.swapProbability = model.swapProbability;
    forest.forest.changeProbability = model.changeProbability;
    forest.forest.perturbProbability = model.perturbProbability;
    forest.forest.perturbWidth = model.perturbWidth;
    forest.forest.ruleGibbsProbability = model.ruleGibbsProbability;
    forest.forest.birthProbability = model.birthProbability;

    // the forest's optional column restriction: 1-based indices resolved
    // R-side, or NULL for an unrestricted forest reading the full store.
    // Consumed at construction, so the buffer need only outlive the build.
    SEXP forestVarsExpr = PROTECT(slotOrNull(recordExpr, "vars"));
    if (!Rf_isNull(forestVarsExpr)) {
      if (!Rf_isInteger(forestVarsExpr))
        Rf_error("forest variables must be resolved integer column indices");
      R_xlen_t numColumns = Rf_xlength(forestVarsExpr);
      storage.columns[f].resize(static_cast<size_t>(numColumns));
      for (R_xlen_t j = 0; j < numColumns; ++j) {
        int column = INTEGER(forestVarsExpr)[j];
        if (column < 1 || static_cast<size_t>(column) > numPredictors)
          Rf_error("forest variable column out of range");
        storage.columns[f][static_cast<size_t>(j)] =
          static_cast<size_t>(column - 1);
      }
      forest.forest.columns = storage.columns[f].data();
      forest.forest.numColumns = storage.columns[f].size();
    }
    UNPROTECT(1);

    // independent per-forest interaction constraints (the calibrated-additivity
    // causal use) and block-additive partitions: each forest resolves its own
    // prior R-side over the columns it may split on, and the engine intersects
    // a restricted forest's block rows with its column mask at install
    SEXP interactionsExpr = PROTECT(slotOrNull(recordExpr, "interactions"));
    applyForestInteractions(interactionsExpr, numPredictors, forest.forest,
                            storage.pairs[f]);
    SEXP blocksExpr = PROTECT(slotOrNull(recordExpr, "blocks"));
    applyForestBlocks(blocksExpr, numPredictors, forest.forest.numTrees,
                      forest.forest, storage.blockGroups[f],
                      storage.blockCounts[f]);
    UNPROTECT(2);
  }
}

// Transposes the data object's per-forest bases from R's COLUMN-major layout
// into the engine's ROW-major contract and borrows them onto the spec, which
// the chains copy at construction, with what each forest multiplies. A forest
// the list does not reach, or whose entry is null, multiplies nothing and
// keeps the dense all-ones column the engine synthesizes. A numeric forest
// that states no sd is handed the scale the data object records for it,
// checked here and nowhere else; the statements are read first
// (applyForestStatements).
void applyForestBases(const ParsedData& data, bartcore::AmplitudeSpec& spec,
                      AmplitudeSpecStorage& storage) {
  size_t n = data.numObservations;
  storage.bases.resize(spec.forests.size());
  for (size_t f = 0; f < spec.forests.size() && f < data.bases.size(); ++f) {
    const double* values = data.bases[f];
    if (values == NULL) continue;
    size_t q = data.basisColumns[f];
    std::vector<double>& rowMajor = storage.bases[f];
    rowMajor.resize(n * q);
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < q; ++j) {
        double value = values[j * n + i];
        if (!std::isfinite(value))
          Rf_error("a forest basis value is not finite");
        rowMajor[i * q + j] = value;
      }
    spec.forests[f].basis = rowMajor.data();
    spec.forests[f].numBasisColumns = q;
    spec.forests[f].kind = data.basisKinds[f];
    SEXP scaleExpr = f < data.basisScales.size() ? data.basisScales[f]
                                                  : R_NilValue;
    if (data.basisKinds[f] != bartcore::ForestKind::numeric ||
        !std::isnan(spec.forests[f].sd) || Rf_isNull(scaleExpr))
      continue;
    R_xlen_t length = Rf_xlength(scaleExpr);
    bool valid = Rf_isReal(scaleExpr) && static_cast<size_t>(length) == q;
    for (R_xlen_t j = 0; valid && j < length; ++j)
      valid = std::isfinite(REAL(scaleExpr)[j]) && REAL(scaleExpr)[j] > 0.0;
    if (!valid)
      Rf_error("'basis.scale' entry %lu must hold one positive finite number "
               "for each column of that forest's basis: it has %ld and the "
               "basis %lu column%s",
               static_cast<unsigned long>(f + 1), static_cast<long>(length),
               static_cast<unsigned long>(q), q == 1 ? "" : "s");
    spec.forests[f].basisScale = REAL(scaleExpr)[0];
  }
}

// One number or NA from a forest record's slot, NA where the slot holds no
// single number.
double forestRecordNumber(SEXP recordExpr, const char* name) {
  SEXP valueExpr = slotOrNull(recordExpr, name);
  if (!Rf_isReal(valueExpr) || Rf_xlength(valueExpr) != 1)
    Rf_error("a forest record's '%s' must hold one number, or NA", name);
  return REAL(valueExpr)[0];
}

// What each forest states of its size and its coefficient's prior, handed to
// the engine as written: `sd` in the response's units and `amplitude.df` the
// df of a Student-t coefficient, +Inf for a normal one, NA where none is stated.
// Beside them `share`, a sharer's part of the total as its first creation set
// it, NA where none is recorded; a record without the slot records none.
// Nothing is derived here: the engine holds the map and its defaults, and a forest's kind comes
// from the data object (applyForestBases).
void applyForestStatements(SEXP recordsExpr, bartcore::AmplitudeSpec& spec) {
  for (size_t f = 0; f < spec.forests.size(); ++f) {
    SEXP recordExpr = VECTOR_ELT(recordsExpr, static_cast<R_xlen_t>(f));
    bartcore::ForestSpec& forest = spec.forests[f];
    double sd = forestRecordNumber(recordExpr, "sd");
    double df = forestRecordNumber(recordExpr, "amplitude.df");
    if (!ISNAN(sd)) forest.sd = sd;
    if (!ISNAN(df)) forest.amplitudeDf = df;
    if (Rf_isNull(slotOrNull(recordExpr, "share"))) continue;
    double share = forestRecordNumber(recordExpr, "share");
    if (ISNAN(share)) continue;
    if (!(share > 0.0 && share <= 1.0))
      Rf_error("a forest record's 'share' must be in (0, 1], or NA");
    forest.share = share;
  }
}

// Refuses records whose shares do not name one group: a forest with no basis
// stating no sd and no df recorded with no share beside one recorded with a
// share, which a creation never writes. Reads the kinds applyForestBases set.
void refuseUnsharedSharer(const bartcore::AmplitudeSpec& spec) {
  bool anyShare = false, anyUnshared = false;
  for (const bartcore::ForestSpec& forest : spec.forests) {
    if (forest.kind != bartcore::ForestKind::none || !std::isnan(forest.sd) ||
        !std::isnan(forest.amplitudeDf))
      continue;
    if (std::isfinite(forest.share)) anyShare = true;
    else anyUnshared = true;
  }
  if (anyShare && anyUnshared)
    Rf_error("the model's forest records give a share of the prior total to "
             "some forests that take it and not to others");
}

// The model's forest records, each a dbartsForestRecord; an empty list where
// the model records none.
SEXP modelForestRecords(SEXP modelExpr) {
  SEXP recordsExpr = slotOrNull(modelExpr, "forests");
  if (!Rf_isNewList(recordsExpr))
    Rf_error("the model's 'forests' must be a list of forest records");
  return recordsExpr;
}

// The multi-forest twin of applyVarianceRecord: the forests' configuration
// arrives on the model's forest records, one per forest. A model of fewer
// than two leaves the fit single-forest and returns false. The bases
// themselves ride the data object; createHolder cross-checks the two halves.
bool applyForestRecords(SEXP modelExpr, const ParsedModel& model,
                        const ParsedData& data, size_t numTrees,
                        bartcore::AmplitudeSpec& spec,
                        AmplitudeSpecStorage& storage) {
  SEXP recordsExpr = PROTECT(modelForestRecords(modelExpr));
  if (Rf_xlength(recordsExpr) < 2) {
    UNPROTECT(1);
    return false;
  }
  applyAmplitudeSpec(recordsExpr, model, numTrees, data.numPredictors, spec,
                     storage);
  // the anchor s and the response units in one s that the data object
  // records, so a re-creation over a swapped response rebuilds on them; a
  // data object without the record computes both afresh
  if (!std::isnan(data.forestAnchor)) {
    spec.anchor = data.forestAnchor;
    spec.unit = data.forestUnit;
  }
  applyForestStatements(recordsExpr, spec);
  UNPROTECT(1);
  return true;
}

// The families a K-forest coupling admits, and why each door is shut: null for
// gaussian, probit and logistic, the reason otherwise. Admission turns on the
// calibration map having a latent scale to state its leaf scales against, and
// on the family's own parameter block being shown to interleave with the
// amplitude block. The two creation routes ask this separately rather than
// sharing a gate, since only one runs the whole offender cascade below.
const char* refusedAmplitudeFamilyReason(bartcore::ResponseFamily family) {
  switch (family) {
  case bartcore::ResponseFamily::gaussian:
  case bartcore::ResponseFamily::probit:
  case bartcore::ResponseFamily::logistic:
    return NULL;
  case bartcore::ResponseFamily::aft:
    return "an AFT (survival) response: it draws sigma, which the coupling "
           "pins, and its censoring status reaches no K-forest creation path";
  case bartcore::ResponseFamily::ordinal:
    return "an ordinal response: its threshold block is not shown to interleave "
           "with the amplitude block";
  case bartcore::ResponseFamily::nbinom:
    return "a count (nbinom) response: its shape block is not shown to "
           "interleave with the amplitude block";
  }
  return "this response family";
}

// The leaf scale the R surface writes for a family that names none, mirroring
// defaultLeafScale() in R/model.R. The K-forest gate reads it so "a non-default
// leaf scale" means the same thing under every family: the literal 0.5 it used
// to compare against is GAUSSIAN'S, inlined while the coupling was gaussian.
double defaultLeafScale(bartcore::ResponseFamily family) {
  switch (family) {
  case bartcore::ResponseFamily::probit:
  case bartcore::ResponseFamily::ordinal:
  case bartcore::ResponseFamily::nbinom:
    return 3.0;
  case bartcore::ResponseFamily::logistic:
    return std::numbers::pi * std::sqrt(3.0);
  // gaussian and aft state the scale in response units, below. Every
  // enumerator is listed and there is no default arm: a family added without
  // one must fail the build rather than silently take gaussian's 0.5, and its
  // arm must be added to R's defaultLeafScale in the same change.
  case bartcore::ResponseFamily::gaussian:
  case bartcore::ResponseFamily::aft:
    break;
  }
  return 0.5;
}

// Every option the amplitude chain constructor does not read, refused rather
// than dropped in silence: the calibration map fixes every forest's leaf scale
// and k, buildSpecifiedForest takes no DART or split probabilities, the
// constant leaf is the single instantiation, the variance forest is built
// only by the single-forest constructor, the cut cap
// and the test surface are left undefined, and the gaussian response
// distribution is not the Student-t mixture. The tree-move mixture is NOT on
// the list: every forest of the coupling is built with the control's own
// mixture, and one stating its own takes it from the move install. The R
// surface refuses the same list ahead of this backstop, which is what a
// direct dbarts.h consumer meets.
//
// Where a forest with no basis states no sd (bartcore::forestsTakeLeafPrior),
// the fitting function's leaf prior is its size: k, a k hyperprior and a named
// sd reach the engine, which reads them there.
void refuseUnsupportedAmplitudeComposition(
    bartcore::ResponseFamily family, const ParsedModel& model,
    const ParsedData& data, const bartcore::SamplerOptions& options,
    const bartcore::AmplitudeSpec& spec) {
  // the forests' kinds ride the data object and are copied onto the spec
  // later (applyForestBases); read here so the refusal can see who takes it.
  // The copy leaves scope before any Rf_error below, which would leak it.
  bool shared;
  {
    std::vector<bartcore::ForestSpec> statements = spec.forests;
    for (size_t f = 0; f < statements.size() && f < data.basisKinds.size(); ++f)
      statements[f].kind = data.basisKinds[f];
    shared = bartcore::forestsTakeLeafPrior(statements);
  }
  if (const char* refused = refusedAmplitudeFamilyReason(family))
    Rf_error("a model of several forests does not support %s", refused);
  if (!data.predictors.isDenseColumnar())
    Rf_error("a model of several forests requires dense predictors");
  const char* offender = NULL;
  if (options.useDart) offender = "a DART tree prior";
  else if (options.splitProbabilities != NULL) offender = "split probabilities";
  else if (!model.monotoneDirections.empty()) offender = "monotone constraints";
  else if (options.numLeafCovariates != 0 || options.gpLeaves)
    offender = "a linear or Gaussian-process leaf prior";
  else if (model.updateK && !shared) offender = "a k hyperprior";
  else if (model.k != 2.0 && !shared) offender = "a non-default k";
  else if (model.nodeScale != defaultLeafScale(family))
    offender = "a non-default leaf scale";
  // the leaf-scale gate above does not fire on a model that names its
  // calibration in response units instead, and the calibration map would drop
  // it in silence, so it is its own offender
  else if (std::isfinite(model.namedSd) && !shared)
    offender = "a named leaf-prior sd";
  else if (std::isfinite(model.residualDf)) offender = "Student-t residuals";
  else if (options.numVarianceTrees > 0) offender = "a variance forest";
  else if (options.fp32Residual) offender = "single-precision storage";
  else if (data.numTestObservations > 0) offender = "test predictors";
  if (offender == NULL) {
    // a uniform cut cap is the only one the amplitude chain keeps; it nulls the
    // per-variable vector outright
    for (size_t j = 1; j < data.numPredictors; ++j)
      if (data.maxNumCuts[j] != data.maxNumCuts[0]) {
        offender = "per-column cut counts";
        break;
      }
  }
  if (offender != NULL)
    Rf_error("a model of several forests does not support %s; drop it or fit a "
             "single-forest model", offender);
}

// A sampler created over a data handle holds no raw predictor values, so
// the raw-x mutation surface has nothing to work from; a CSC-built sampler
// holds only borrowed slices and refuses the same surface by design.
void refusePredictorMutation(const bartcore::SamplerBase& sampler,
                             const char* caller) {
  const bartcore::ColumnStore& data = sampler.data();
  if (data.acceptsNewRawPredictors()) return;
  if (data.builtFromCsc)
    Rf_error("%s: sparse predictors fix the design at creation; make a new "
             "sampler instead", caller);
  Rf_error("%s: requires a sampler that owns its predictors; data-handle "
           "views hold none", caller);
}

// The predictor-MUTATION surface (setPredictor, updatePredictor, and the
// per-observation sessions) re-quantizes columns from a new dense column, so
// unlike whole-data setData it runs on CSC/mixed stores too (they retain
// their slices; a mutated column repoints at engine-owned nonzeros). Cut
// installation and state restore re-quantize from those same retained
// slices, so they share this guard rather than carrying one of their own.
// Only a data-handle view, which keeps
// no raw source at all, is refused here; a per-observation caller additionally
// refuses a CSC-backed target column by name below.
void refuseMutationOnView(const bartcore::SamplerBase& sampler,
                          const char* caller) {
  if (!sampler.data().hasRequantizeSource())
    Rf_error("%s: requires a sampler that owns its predictors; data-handle "
             "views hold none", caller);
}

// storeSample adds the test offset to every reported channel AFTER the forests
// are blended, so on the one multi-forest model whose test blend IS defined
// (the multinomial softmax) it would shift the reported probabilities off the
// simplex rather than shift any latent. parseMultinomialData refuses a test
// offset at creation; refuse the post-creation install to match. Ordered after
// refuseUndefinedTestFits at every call site, so an amplitude coupling keeps
// its own message.
//
// The flat vector stays refused on the softmax coupling FOREVER, and truthfully
// - after the blend it leaves the simplex, and before it a common
// per-observation shift is the softmax's own null direction. What the coupling
// does carry is the per-category matrix, so the message names it rather than
// leaving a caller to conclude the test rows admit no offset at all. The
// generic wording stays verbatim for every other multi-forest coupling.
void refuseMultiForestTestOffset(const bartcore::SamplerBase& sampler,
                                 const char* caller) {
  bartcore::SamplerShape shape = sampler.shape();
  if (shape.numForests < 2) return;
  if (shape.supportsCountsMutation)
    Rf_error("%s: a flat test offset is added to every reported channel after "
             "the categories are blended, which would move the reported "
             "probabilities off the simplex, and before the blend a common "
             "per-observation shift is inert; write an nTest x K matrix "
             "through the category test offset channel", caller);
  Rf_error("%s: a multi-forest sampler adds a test offset after its forests "
           "are blended, which would move the reported values off the "
           "softmax scale; it carries no test offset", caller);
}

// Validates a category offset argument in place and returns its values,
// borrowed from R for the call's duration; a null expression yields null. The
// shared check behind every category-offset entrance, train, test and predict:
// anything non-null must be a real matrix of exactly n x K. The DIMENSIONS are
// checked, not the length, for the reason the counts entrance checks them - a
// transposed matrix carries exactly n*K entries and would shift every cell by
// another cell's offset. Every entry must be FINITE: an infinity propagates
// through the log-sum-exp margin into a NaN for every category at that row, and
// an NA is not a shift.
const double* validateCategoryOffset(SEXP offsetExpr, size_t n, size_t K,
                                     const char* caller) {
  if (Rf_isNull(offsetExpr)) return NULL;
  SEXP dimsExpr = Rf_getAttrib(offsetExpr, R_DimSymbol);
  if (!Rf_isReal(offsetExpr) || Rf_xlength(dimsExpr) != 2 ||
      static_cast<size_t>(INTEGER(dimsExpr)[0]) != n ||
      static_cast<size_t>(INTEGER(dimsExpr)[1]) != K)
    Rf_error("%s: requires a real matrix of %lu observations x %lu categories",
             caller, static_cast<unsigned long>(n),
             static_cast<unsigned long>(K));
  const double* src = REAL(offsetExpr);
  for (size_t j = 0; j < n * K; ++j)
    if (!R_finite(src[j]))
      Rf_error("%s: %s", caller,
               bartcore_bridge::categoryOffsetNotFiniteMessage);
  return src;
}

// The same into scratch, for the entrances that INSTALL one: the copy is the
// caller's to swap in - the combiner borrows what it is handed - so nothing is
// retained from R. A null expression clears (out empty).
void parseCategoryOffset(SEXP offsetExpr, size_t n, size_t K,
                         std::vector<double>& out, const char* caller) {
  out.clear();
  const double* src = validateCategoryOffset(offsetExpr, n, K, caller);
  if (src == NULL) return;
  out.assign(src, src + n * K);
}

// The test twin, whose row count is the CURRENT test store's: without test rows
// there is nothing for a per-test-row offset to describe, and accepting one
// would leave it silently unread. The engine sizes nothing off it, so this is
// the only place the shape is pinned to the test store.
void parseCategoryTestOffset(SEXP offsetExpr, size_t nTest, size_t K,
                             std::vector<double>& out, const char* caller) {
  out.clear();
  if (Rf_isNull(offsetExpr)) return;
  if (nTest == 0)
    Rf_error("%s: requires test data: it carries one row per test row",
             caller);
  parseCategoryOffset(offsetExpr, nTest, K, out, caller);
}

// Every test-side channel now carries its own per-category offset - the
// reported test blend through the resident nTest x K one, and predict through
// the per-call matrix it takes - so a sampler holding a train category offset
// has a test surface that can express one. What is NOT expressible is deriving
// one from the other: the test rows are other rows, so an unset test offset
// means zero there, and predict refuses rather than guess (both stated at their
// entrances below). Installing test predictors under a resident test offset is
// refused for the same reason - the offset describes rows that are being
// replaced.
void refuseStaleCategoryTestOffset(bool hasCategoryTestOffset,
                                   const char* caller) {
  if (!hasCategoryTestOffset) return;
  Rf_error("%s: this sampler carries an nTest x K category test offset, one "
           "row per CURRENT test row; clear it with a null category test "
           "offset before replacing those rows", caller);
}

// A data handle is a built column store (cuts + codes) shared by row-subset
// view samplers; internal, held by external
// pointer. The pointer's protection slot pins the data expression whose x the
// store borrows.
void dataHandleFinalizer(SEXP ptrExpr) {
  bartcore::ColumnStore* store =
    static_cast<bartcore::ColumnStore*>(R_ExternalPtrAddr(ptrExpr));
  if (store == NULL) return;
  delete store;
  R_ClearExternalPtr(ptrExpr);
}

bartcore::ColumnStore& dataHandleFromExpression(SEXP ptrExpr) {
  bartcore::ColumnStore* store =
    static_cast<bartcore::ColumnStore*>(R_ExternalPtrAddr(ptrExpr));
  if (store == NULL)
    Rf_error("data handle function called on NULL external pointer");
  return *store;
}

/// Refuses a chi-squared residual prior of df 2 or below beside a variance
/// forest of two or more trees, which \p modelExpr's variance record states.
/// Such a forest gives each tree a prior chosen so that the product has the
/// residual prior's mean of sigma^2, finite only above df 2, and the
/// calibration is NaN below it; one tree takes the residual prior itself.
/// Called after parseModel and before anything is written.
void refuseVarianceCalibration(const ParsedModel& model, SEXP modelExpr) {
  if (model.sigmaIsFixed || model.sigmaDf > 2.0) return;
  SEXP varianceExpr = PROTECT(slotOrNull(modelExpr, "variance"));
  SEXP nTreesExpr = PROTECT(
    Rf_isNull(varianceExpr) ? R_NilValue : slotOrNull(varianceExpr, "n.trees"));
  // a malformed record is applyVarianceRecord's to refuse
  int numTrees = Rf_isInteger(nTreesExpr) && Rf_xlength(nTreesExpr) == 1
    ? INTEGER(nTreesExpr)[0] : 0;
  UNPROTECT(2);
  if (numTrees < 2) return;
  Rf_error("a variance forest of %d trees does not support a residual prior "
           "df of %g: its leaves are calibrated to the prior mean of "
           "sigma^2, which is infinite at df 2 or below; give chisq() a df "
           "above 2, or use varianceForest(n.trees = 1)",
           numTrees, model.sigmaDf);
}

// A binomial response's successes, counts[, 1], and trials, rowSums(counts),
// read off an n x 2 column-major integer count matrix: a count negative or NA
// (INT_MIN, so negative) is refused naming its rows, and trials past
// bartcore::maximumCount by the cap's phrasing, summed in double so that two
// large counts cannot overflow.
void readBinomialCounts(const int* counts, size_t n,
                        std::vector<double>& successes,
                        std::vector<double>& trials, const char* caller) {
  std::string rows;
  size_t numBad = 0;
  for (size_t i = 0; i < n; ++i) {
    if (counts[i] >= 0 && counts[n + i] >= 0) continue;
    if (++numBad <= 5)
      rows += (numBad > 1 ? ", " : "") + std::to_string(i + 1);
  }
  if (numBad > 0)
    Rf_error("%s: a binomial response's successes and failures must be "
             "non-negative whole numbers; row(s) %s%s", caller, rows.c_str(),
             numBad > 5 ? ", ..." : "");
  successes.resize(n);
  trials.resize(n);
  for (size_t i = 0; i < n; ++i) {
    successes[i] = static_cast<double>(counts[i]);
    trials[i] = successes[i] + static_cast<double>(counts[n + i]);
    if (trials[i] > bartcore::maximumCount)
      bartcore_bridge::refuseCountOverCap(
        caller, "logistic", "the trials",
        "each trial is a Polya-Gamma draw per sweep");
  }
}

// Under logistic, a data object carrying a counts slot holds a binomial
// response: successes and failures, its two columns. The data's y is then
// not read, the successes taking its place, as a multinomial fit's counts
// take its place. A slot of any other width is refused, K >= 3 pointing at
// multinomial.
void parseBinomialCounts(ParsedData& data, SEXP dataExpr,
                         const char* caller = "sampler creation") {
  SEXP countsExpr = bartcore_bridge::readNullableSlot(dataExpr, "counts");
  if (Rf_isNull(countsExpr)) return;
  // dims is an attribute of the slot, rooted by the data object; the PROTECT
  // is what the PROTECT-balance analyzer reads
  SEXP dimsExpr = PROTECT(Rf_getAttrib(countsExpr, R_DimSymbol));
  if (!Rf_isInteger(countsExpr) || Rf_xlength(dimsExpr) != 2 ||
      static_cast<size_t>(INTEGER(dimsExpr)[0]) != data.numObservations)
    Rf_error("a binomial response's counts must be an n x 2 integer matrix "
             "of successes and failures, one row per observation");
  int numColumns = INTEGER(dimsExpr)[1];
  UNPROTECT(1);
  if (numColumns >= 3)
    Rf_error("the data carry an n x %d count matrix: family \"logistic\" "
             "takes two columns, successes and failures, and family "
             "\"multinomial\" fits %d categories", numColumns, numColumns);
  if (numColumns != 2)
    Rf_error("a binomial response's counts must be an n x 2 integer matrix "
             "of successes and failures, one row per observation");
  readBinomialCounts(INTEGER(countsExpr), data.numObservations,
                     data.binomialSuccesses, data.binomialTrials, caller);
  data.y = data.binomialSuccesses.data();
}

// All-ones weights run as no weights: the data object keeps them as given, and
// the engine is handed none. That holds for probit, ordinal, nbinom and
// multinomial, where a vector of ones is the unweighted model; logistic and
// gaussian keep an all-ones vector, which they treat as weights. A multinomial
// sampler reports the logistic family, so a live sampler is asked through its
// shape; its creation drops them itself (parseMultinomialData).
static bool dropsUnitWeights(bartcore::ResponseFamily family) {
  return family == bartcore::ResponseFamily::probit ||
         family == bartcore::ResponseFamily::ordinal ||
         family == bartcore::ResponseFamily::nbinom;
}

static bool dropsUnitWeights(const bartcore::SamplerShape& shape) {
  return shape.supportsCountsMutation || dropsUnitWeights(shape.family);
}

static bool allOnes(const double* weights, size_t n) {
  for (size_t i = 0; i < n; ++i)
    if (weights[i] != 1.0) return false;
  return true;
}

static void dropUnitWeights(ParsedData& data) {
  if (data.weights != NULL && allOnes(data.weights, data.numObservations))
    data.weights = NULL;
}

// Shared parse/validate prologue of the two sampler-creation paths: fills
// the parsed views from the specification objects, resolves the response
// family, applies the fixed-sigma variance semantics, and enforces the
// binary weight policy at creation.
bartcore::ResponseFamily parseSamplerSpecification(
    SEXP controlExpr, SEXP modelExpr, SEXP dataExpr, const char* familyName,
    ParsedControl& control, ParsedModel& model, ParsedData& data,
    bool& sigmaIsFixed) {
  parseControl(control, controlExpr);
  parseData(data, dataExpr);
  if (std::strcmp(familyName, "logistic") == 0)
    parseBinomialCounts(data, dataExpr);
  parseModel(model, modelExpr, data.numPredictors);
  refuseVarianceCalibration(model, modelExpr);
  parseProposalProbs(model, controlExpr);
  // the binary latent families are named by the family the creation is
  // handed, which the R surface resolves
  model.responseIsBinary = std::strcmp(familyName, "probit") == 0 ||
                           std::strcmp(familyName, "logistic") == 0;

  bartcore::ResponseFamily family = resolveFamily(model, familyName);
  // probit and ordinal weights are 0 and 1 under either reading, the rows in,
  // which the engine reads as the active-row mask. nbinom's are counts however
  // the sampler was made, 0/1 counts reading as the mask does
  if (family == bartcore::ResponseFamily::probit ||
      family == bartcore::ResponseFamily::ordinal)
    model.weightsReading = bartcore::WeightsReading::precision;
  sigmaIsFixed = !model.responseIsBinary && model.sigmaIsFixed;
  // documented semantics: fixed(value) holds the residual variance at
  // value, so sigma enters as sqrt(value) and is never drawn
  if (sigmaIsFixed) data.sigmaEstimate = std::sqrt(model.fixedSigmaSq);
  bartcore_bridge::enforceBinaryWeightPolicy(family, data.weights,
                                            data.numObservations,
                                            "sampler creation");
  if (dropsUnitWeights(family)) dropUnitWeights(data);
  // the response-support rule, stated once for creation and every mutation
  // conduit: the R surface checks it first, so this is a no-op there and the
  // real gate for the flat C API, which has no R layer ahead of it
  const double* trials =
    data.binomialTrials.empty() ? NULL : data.binomialTrials.data();
  bartcore_bridge::validateResponseSupport(family,
                                           model.numOrdinalCategories, data.y,
                                           data.numObservations,
                                           "sampler creation", trials);
  bartcore_bridge::refuseWeightedTrialsOverCap(
    "sampler creation", data.weights, trials, data.numObservations);
  // a fixed shape r is a Polya-Gamma draw per unit per row per sweep, the
  // cost the logistic counts carry; the grid a drawn one comes from stops at 50
  if (family == bartcore::ResponseFamily::nbinom &&
      model.shape > bartcore::maximumCount)
    bartcore_bridge::refuseCountOverCap(
      "sampler creation", "nbinom", "a fixed 'shape'",
      "each unit of the shape is a Polya-Gamma draw per row per sweep");
  // a weighted truncated-latent draw is not a coherent likelihood; AFT v1
  // rejects weights
  if (family == bartcore::ResponseFamily::aft && data.weights != NULL)
    Rf_error("aft (survival) models do not support case weights");
  // nbinom weights are counts, held to the policy above; a row of count w
  // draws w (y + r) units, r at the grid's largest point where it is drawn
  if (family == bartcore::ResponseFamily::nbinom)
    bartcore_bridge::refuseWeightedCountsOverCap(
      "sampler creation", data.weights, data.y, data.numObservations,
      model.shape, !(model.shape > 0.0));
  // Student-t continuous errors: a finite resid.df selects the scale-mixture
  // error distribution - a positive value fixes the degrees of freedom, 0
  // estimates them on the grid. Only the gaussian family carries it; NaN
  // (absent) keeps Gaussian errors.
  if (std::isfinite(model.residualDf)) {
    if (family != bartcore::ResponseFamily::gaussian)
      Rf_error("a continuous gaussian response is required for Student-t "
               "residuals ('resid.df')");
    if (model.residualDf < 0.0)
      Rf_error("'resid.df' must be positive to fix the degrees of freedom, "
               "or 0 to estimate them");
  }
  return family;
}

// The starting residual sd is a REQUIRED input of every creation path that
// hands one to the engine: it seeds sigma and calibrates the residual-variance
// prior's scale (initialSigma_ and sigmaSqPrior_.scale), so an unresolved
// NA_real_ makes both NaN and every draw after them NaN - silently, and past
// repair, since setSigma writes the value but not the poisoned prior scale.
// dbartsData's @sigma defaults to NA and only the R resolution layer fills it
// (estimateStartingSigma), so this is the gate for a caller that arrives with a
// raw specification - the flat C API, which has no layer ahead of it. Keyed on
// the family alone: gaussian and aft read sigmaEstimate at chain construction,
// buildVarianceForest included - it calibrates the variance forest's own
// scale leaf from the same value before pinning the scalar sigma at 1, so a
// heteroscedastic sampler needs a resolved @sigma too - while the
// fixed-unit-scale families (probit, logistic, ordinal, nbinom) never read
// the value and keep the NA their R path leaves them.
void requireResolvedSigmaEstimate(bartcore::ResponseFamily family,
                                  double sigmaEstimate) {
  if (family != bartcore::ResponseFamily::gaussian &&
      family != bartcore::ResponseFamily::aft)
    return;
  if (std::isfinite(sigmaEstimate) && sigmaEstimate > 0.0) return;
  Rf_error("sampler creation: a gaussian or aft sampler calibrates its "
           "residual variance prior from a starting estimate of sigma, which "
           "the data specification leaves unresolved (data@sigma is NA); "
           "supply a positive value, as dbarts() and dbartsSpec() do");
}

} // namespace

namespace bartcore_bridge {

// A whole-model mutation (setModel) reprices only forest 0: Chain::setModel's
// prior installation touches forests_[0] alone, so on a multi-forest sampler
// the other forests would keep a leaf scale against an uncalibrated prior.
// A whole-data mutation (setData) replaces every forest, and a coupling that
// owns its counts (supportsCountsMutation, the multinomial softmax) takes it
// with the new rows' counts; it is refused on any other coupling of several
// forests (BCF) because each forest's amplitude basis is COPIED at the width
// and observation count it was installed at, and combinedFits, the
// reparameterization and the amplitude conditional all index it per row, so
// a replacement that grew n would over-read every basis and a fixed-n one
// would silently re-pair the old bases with new rows - a lifted refusal must
// take the bases in the same call. setForestBasis, the one supported basis
// swap, routes through the combiner and stays allowed; setResponse is opt-in
// and scale-pinned rather than refused, and carries its own condition in
// refuseMultiForestResponseMutation below.
// External linkage: the flat C API (C_interface.cpp) answers the same
// condition on its own setTestOffset entry, through the predicate below.
bool isMultiForest(const bartcore::SamplerBase& sampler) {
  return sampler.shape().numForests >= 2;
}

void refuseMultiForestMutation(const bartcore::SamplerBase& sampler,
                               const char* caller) {
  if (!bartcore_bridge::isMultiForest(sampler)) return;
  Rf_error("%s: a multi-forest sampler fixes its data at creation; make a "
           "new sampler instead", caller);
}

// A donor warm start would ANSWER at more than one forest rather than raise:
// installForests reassembles each chain's trees from a saved slot but takes
// hasAmplitudes/amplitudes/amplitudeVariances off the donor's LIVE chain
// state, so a slot-sourced multi-forest install pairs one draw's forests with
// another's glue and the fit comes back legal-looking and miscalibrated -
// the silent-wrong-answer shape rather than a bug a run would show. Nothing
// covers the result: no R test, no component pin above one forest, no
// equivalence scenario, no calibration evidence. Refuse it at the forest
// count until something does; a single-forest sampler is untouched, and the
// K-forest softmax is caught here too, having no coverage of its own either.
// The OTHER initialization is not refused: growForestFromRoot composes through
// the combiner inside its own sweep - drawForestGlue, formForestResponse and
// drawGlue, the same calls run() makes - and its two-forest branch is
// exercised from R (test-prior-init-composed-distribution.R) and pinned in
// tests/cpp.
void refuseMultiForestWarmStart(const bartcore::SamplerBase& sampler,
                                const char* caller) {
  size_t numForests = sampler.shape().numForests;
  if (numForests < 2) return;
  Rf_error("%s: a multi-forest sampler (%lu forests) has no tested warm "
           "start from a donor; draw from the prior or grow from the root "
           "instead", caller, static_cast<unsigned long>(numForests));
}

// The response, offset and weight conduits are one rule under three names. The
// coupling must re-derive every per-forest residual AND precision from y and w
// each sweep, caching nothing across sweeps (supportsResponseMutation), and the
// response transform must stay where the per-forest leaf calibrations were
// stated against it: updateScale = TRUE would re-anchor it while both forests
// keep the old calibration, silently decalibrating them. NA is not FALSE here -
// only an explicit FALSE takes the permitted branch. The offset conduit is the
// response-side swap under a different pointer (for a gaussian response
// setOffset(yBuild - yNew, FALSE) re-maps through the pinned transform exactly
// as setResponse(yNew, FALSE) does), so it carries both conditions; a coupling
// that does not opt in has no offset semantics at all, since the K-forest
// softmax is invariant to a common per-observation shift. Weights carry no
// scale - setWeights never moves the transform, and BCF's scaledResponseSd is
// unweighted - so only the opt-in half applies to them, unless the call also
// asks for the transform to be re-derived over the rows the weights leave in.
// A mask is no response conduit - every coupling takes one - so it is held to
// the scale half alone, on the same request, and so are the case weights of a
// coupling that owns its counts, which reads them as counts of its rows. That
// coupling has no response scale, so on it both take the request and derive
// nothing.
// External linkage: the flat C API reuses this guard's SCALE arm on its own
// setResponse and setOffset entries, and answers the conduit arm - a fixed
// property of the sampler, so no argument would have worked - through the
// predicate below rather than by unwinding.
bool responseConduitIsFixed(const bartcore::SamplerShape& shape) {
  return shape.numForests >= 2 && !shape.supportsResponseMutation;
}

void refuseMultiForestResponseMutation(const bartcore::SamplerBase& sampler,
                                       const char* caller,
                                       ResponseConduit conduit,
                                       int updateScale) {
  bartcore::SamplerShape shape = sampler.shape();
  bool scaleHalfOnly = conduit == ResponseConduit::activeRows ||
                       (conduit == ResponseConduit::weights &&
                        shape.supportsCountsMutation);
  if (!scaleHalfOnly && responseConduitIsFixed(shape)) {
    // A coupling that owns its response as a count matrix does not fix it at
    // creation - it swaps through its own entry - so naming the channel is the
    // whole repair. The offset conduit names the
    // other half: a flat offset really is inert under a softmax, but an n x K
    // one is not, and it has its own entry too. Both this bridge and the flat C
    // API call this helper, so the hint lands on both surfaces, which is the
    // point: a guard that exists so two surfaces cannot state different rules
    // must not be made to state two.
    if (shape.supportsCountsMutation) {
      if (conduit == ResponseConduit::offset)
        Rf_error("%s: this sampler's offset is its n x K category matrix, "
                 "which a flat offset cannot express; write it through the "
                 "category offset channel", caller);
      Rf_error("%s: this sampler's response is its n x K count matrix; replace "
               "it through the counts channel", caller);
    }
    const char* fixed = "fixes its response at creation";
    if (conduit == ResponseConduit::offset) fixed = "carries no offset";
    else if (conduit == ResponseConduit::weights)
      fixed = "fixes its case weights at creation";
    Rf_error("%s: this multi-forest sampler %s; make a new sampler instead",
             caller, fixed);
  }
  // the K-forest softmax has no response scale to move, so its mask and its
  // case weights take the request and derive nothing
  bool rowsOnCounts = scaleHalfOnly && shape.supportsCountsMutation;
  if (shape.numForests >= 2 && updateScale != FALSE && !rowsOnCounts) {
    const char* what = "a response swap";
    if (conduit == ResponseConduit::offset) what = "an offset swap";
    else if (conduit == ResponseConduit::weights) what = "a case-weight swap";
    else if (conduit == ResponseConduit::activeRows)
      what = "an active-row mask";
    Rf_error("%s: a multi-forest sampler supports %s only with "
             "updateScale = FALSE, which pins the response transform its "
             "per-forest leaf calibrations are stated against", caller, what);
  }
}

// A saved gp draw is a set of kernel weights: it has no
// mean term a new response shift could be carried into and no record of the
// center, scale or lengthscale it replays under, so the conversions every
// other leaf model's saved draws get have nothing to act on.
// External linkage: the flat C API guards its setResponse and setOffset
// entries with the same call.
bool holdsSavedGPDraws(const bartcore::SamplerShape& shape) {
  return shape.usesFunctionLeaves && shape.numSavedDraws > 0;
}

// The re-anchor of a response that has a scale: gaussian (Student-t and the
// heteroscedastic variants included), aft and nbinom, whose transform or count
// center updateScale re-derives. A probit, logistic or ordinal response is
// scale-free, so updateScale derives nothing for it and moves no saved draw.
// A switch over every enumerator with no default arm, so a family added later
// is classified here or the compiler says it is not (-Wswitch, a warning in the
// package build, which CRAN forbids making an error; tests/cpp, whose
// -Werror=switch would stop it, does not compile this file); an unclassified
// value falls through to the family that has a scale, which keeps the refusal.
static bool familyHasResponseScale(bartcore::ResponseFamily family) {
  switch (family) {
  case bartcore::ResponseFamily::gaussian:
  case bartcore::ResponseFamily::aft:
  case bartcore::ResponseFamily::nbinom:
    return true;
  case bartcore::ResponseFamily::probit:
  case bartcore::ResponseFamily::logistic:
  case bartcore::ResponseFamily::ordinal:
    return false;
  }
  return true;
}

// The refusal is blind to the values - a rule that passed the re-anchors
// leaving the midpoint alone would let one line of calling code through on
// one sweep and stop it on the next - but not to the family: only a family
// with a response scale has one to re-derive, and a scale-free sampler takes
// updateScale = TRUE as setData does.
void refuseSavedGPDrawReanchor(const bartcore::SamplerBase& sampler,
                               const char* caller, int updateScale) {
  if (updateScale == FALSE) return;
  bartcore::SamplerShape shape = sampler.shape();
  if (!holdsSavedGPDraws(shape) || !familyHasResponseScale(shape.family))
    return;
  Rf_error("%s: 'updateScale' cannot be TRUE for a sampler with gp leaves "
           "that holds saved draws: re-derive the scale during burn-in, "
           "before draws are saved (burn-in sweeps, or keepTrees off until "
           "the scale is fixed), or make a new sampler", caller);
}

// No one response transform fits chains on their own offsets, so the refusal
// is the whole answer; a family with no response scale has none to re-derive
// and takes the request.
void refuseChainOffsetRederivation(const bartcore::SamplerBase& sampler,
                                   const char* caller, int updateScale) {
  if (updateScale == FALSE ||
      !familyHasResponseScale(sampler.shape().family) ||
      !sampler.chainsHoldOwnOffsets())
    return;
  Rf_error("%s: 'updateScale' cannot be TRUE while chains hold offsets their "
           "sweep hook wrote, since no one response transform fits chains on "
           "their own offsets; set a sampler-wide offset first, or pass "
           "updateScale = FALSE", caller);
}

// The weight policy, stated once for creation and every mutation conduit: a
// probit or ordinal weight is membership, 0 or 1, the one thing those
// families can read off a weight, since a weighted truncated-normal latent
// likelihood has no tractable form; logistic treats weights as observation
// counts, whole or not (a count multiplies the shape of its PG(w, psi)
// latent), so they must be finite and non-negative, a 0 a row out - an
// infinite count never finishes its draw; gaussian takes any finite
// non-negative weight. The R layer mirrors this, so these errors backstop
// direct-API consumers, and the mutation entries reuse it rather than stating
// a second text.
void refuseCountOverCap(const char* caller, const char* family,
                        const char* what, const char* reason) {
  Rf_error("%s: family \"%s\" requires %s no larger than %.0f; %s", caller,
           family, what, bartcore::maximumCount, reason);
}

void refuseCountOverCapAs(const char* caller, const char* family,
                          const char* what, const char* other) {
  Rf_error("%s: family \"%s\" requires %s no larger than %.0f, as %s does",
           caller, family, what, bartcore::maximumCount, other);
}

void refuseWeightedCountsOverCap(const char* caller, const double* weights,
                                 const double* y, size_t numObservations,
                                 double shape, bool drawsShape) {
  if (weights == NULL || y == NULL) return;
  double r = drawsShape
    ? bartcore::NBShapePrior::grid[bartcore::NBShapePrior::gridSize - 1]
    : shape;
  for (size_t i = 0; i < numObservations; ++i)
    if (weights[i] > 1.0 && weights[i] * (y[i] + r) > bartcore::maximumCount)
      refuseCountOverCap(caller, "nbinom", "'weights' times (y + r)",
                         "each unit of a count is a Polya-Gamma draw per "
                         "sweep");
}

void refuseWeightedTrialsOverCap(const char* caller, const double* weights,
                                 const double* trials,
                                 size_t numObservations) {
  if (weights == NULL || trials == NULL) return;
  for (size_t i = 0; i < numObservations; ++i)
    if (weights[i] > 1.0 && weights[i] * trials[i] > bartcore::maximumCount)
      refuseCountOverCap(caller, "logistic", "'weights' times the trials",
                         "each unit of a count is a Polya-Gamma draw per "
                         "sweep");
}

void refuseBinomialResponseSwap(const bartcore::SamplerShape& shape,
                                const char* caller) {
  if (!shape.holdsTrials) return;
  Rf_error("%s: its response is the n x 2 count pair of successes and "
           "failures, which this entry, taking one vector, does not read; "
           "pass the pair, or the successes against the trials held, to the "
           "R sampler's $setResponse, or make a new sampler", caller);
}

void enforceBinaryWeightPolicy(bartcore::ResponseFamily family,
                               const double* weights,
                               size_t numObservations, const char* caller) {
  if (weights == NULL) return;
  // probit and ordinal weights are membership, a row in at 1 and out at 0,
  // composed with the active-row mask: a weighted truncated-normal latent
  // likelihood is not a coherent model
  if (family == bartcore::ResponseFamily::probit)
    for (size_t i = 0; i < numObservations; ++i)
      if (weights[i] != 0.0 && weights[i] != 1.0)
        Rf_error("probit models do not support weights other than 0 and 1, "
                 "which mark rows in and out of the likelihood: a weighted "
                 "probit has no tractable latent-variable form, and weighted "
                 "binary regression is family = \"logistic\"");
  if (family == bartcore::ResponseFamily::ordinal)
    for (size_t i = 0; i < numObservations; ++i)
      if (weights[i] != 0.0 && weights[i] != 1.0)
        Rf_error("ordinal models do not support weights other than 0 and 1, "
                 "which mark rows in and out of the likelihood: a weighted "
                 "truncated-normal latent likelihood is not a coherent "
                 "model");
  // logistic weights are counts, whole or not, a 0 a row out of the
  // likelihood
  if (family == bartcore::ResponseFamily::logistic)
    for (size_t i = 0; i < numObservations; ++i) {
      if (!(weights[i] >= 0.0) || !std::isfinite(weights[i]))
        Rf_error("logistic weights are observation counts and must be finite "
                 "and non-negative");
      if (weights[i] > bartcore::maximumCount)
        refuseCountOverCap(caller, "logistic", "'weights'",
                           "each unit of a count is a Polya-Gamma draw per "
                           "sweep");
    }
  // nbinom weights are counts as logistic's are, a 0 a row out of the
  // likelihood; the product with the count is capped where y is known
  if (family == bartcore::ResponseFamily::nbinom)
    for (size_t i = 0; i < numObservations; ++i)
      if (!(weights[i] >= 0.0) || !std::isfinite(weights[i]) ||
          weights[i] != std::floor(weights[i]))
        Rf_error("nbinom weights are observation counts and must be "
                 "non-negative whole numbers; an exposure belongs in the "
                 "offset as a log-exposure term");
  // a gaussian weight enters the leaf sufficient statistics as a precision, so
  // a negative one subtracts information and NaN/Inf poisons the sum - both
  // fit silently rather than erroring. !(w >= 0.0) catches NaN. The O(n) scan
  // is at a setter, and the flat entrance has no R layer ahead of it to have
  // scanned already
  if (family == bartcore::ResponseFamily::gaussian)
    for (size_t i = 0; i < numObservations; ++i)
      if (!(weights[i] >= 0.0) || !std::isfinite(weights[i]))
        Rf_error("gaussian case weights must be finite and non-negative: a "
                 "weight is a precision multiplier, sd_i = sigma / sqrt(w_i)");
}

// The post-creation half of that policy: gaussian, logistic and nbinom accept a
// weight change - a count one is a model change with a defined meaning, since
// the counts are its Polya-Gamma shape and the next sweep draws the latents
// against them - probit and ordinal a change of their 0/1 membership, which
// composes with the active-row mask, while aft carries no weights to change
// under any surface.
// The flat C API has no weight entry, so weights reach the engine only through
// the R methods' conduits, which raise through refuseBinaryWeightChange.
static bool familyCarriesNoWeights(const bartcore::SamplerBase& sampler) {
  return sampler.shape().family == bartcore::ResponseFamily::aft;
}

void refuseBinaryWeightChange(const bartcore::SamplerBase& sampler) {
  if (!familyCarriesNoWeights(sampler)) return;
  Rf_error("aft (survival) models do not support case weights, so no "
           "weighted likelihood can be set after creation");
}

// The post-creation half of the response-support policy the R surface applies
// at creation (R/spec.R): mutation must accept exactly what creation does, or a
// swap walks the sampler off its family's support. Two harms, both confirmed:
// probit/ordinal latents drawn against an out-of-support y are silently garbage
// (a non-0/1 y drives probit latents into the hundreds), and an nbinom count
// that is negative underflows NBShapePrior::computeKernel's
// static_cast<size_t>(lround(y)) into a ~1.8e19 histogram allocation - an
// uncatchable crash, not an error. gaussian and aft impose nothing (aft's y is
// a log survival time, any real), so they pass through; multinomial counts are
// not reachable by this conduit. Magnitude is bounded at
// bartcore::maximumCount for the same allocation reason the sign is - the
// histogram holds maxCount + 1 doubles, so y = 1e9 asks for 8 GB where no R
// error can be raised - at creation and at every mutation alike. A
// multinomial sampler reports the logistic family, but the multi-forest
// response guard refuses every conduit that reaches this ahead of it and
// $setData's multinomial branch does not call it, so its counts are never
// read against the binary rule.
// External linkage: the creation prologue and the flat C API both call this, so
// creation and every mutation conduit state one rule.
void validateResponseSupport(bartcore::ResponseFamily family,
                             size_t numCategories, const double* y,
                             size_t numObservations, const char* caller,
                             const double* trials) {
  if (y == NULL) return;
  if (family == bartcore::ResponseFamily::logistic && trials != NULL) {
    for (size_t i = 0; i < numObservations; ++i)
      if (!(y[i] >= 0.0 && y[i] <= trials[i]) || y[i] != std::floor(y[i]))
        Rf_error("%s: a binomial response's successes must be whole numbers "
                 "from 0 to the row's trials", caller);
    return;
  }
  switch (family) {
  case bartcore::ResponseFamily::probit:
  case bartcore::ResponseFamily::logistic:
    for (size_t i = 0; i < numObservations; ++i)
      if (y[i] != 0.0 && y[i] != 1.0)
        Rf_error("%s: a binary (probit/logistic) response must be coded 0 or "
                 "1; fit family = \"gaussian\" for a continuous response",
                 caller);
    break;
  case bartcore::ResponseFamily::ordinal:
    for (size_t i = 0; i < numObservations; ++i)
      if (!std::isfinite(y[i]) || y[i] != std::floor(y[i]) || y[i] < 1.0 ||
          y[i] > static_cast<double>(numCategories))
        Rf_error("%s: an ordinal response must be an integer category index "
                 "in [1, %lu], the coding fixed when the sampler was created; "
                 "make a new sampler to change the category set", caller,
                 static_cast<unsigned long>(numCategories));
    break;
  case bartcore::ResponseFamily::nbinom:
    for (size_t i = 0; i < numObservations; ++i) {
      if (!std::isfinite(y[i]) || y[i] < 0.0 || y[i] != std::floor(y[i]))
        Rf_error("%s: family \"nbinom\" requires a non-negative integer "
                 "(count) response", caller);
      if (y[i] > bartcore::maximumCount)
        refuseCountOverCap(caller, "nbinom", "counts",
                           "the shape grid's count histogram is sized from "
                           "the largest count, so a larger one allocates "
                           "without bound");
    }
    break;
  // gaussian and aft constrain nothing (any real y). Every enumerator is
  // listed and there is no default arm: a family added without one would get
  // NO validation, which is exactly the silent-garbage and huge-allocation
  // pair above, so it must fail the build instead.
  case bartcore::ResponseFamily::gaussian:
  case bartcore::ResponseFamily::aft:
    break;
  }
}

const char* const categoryOffsetRequiredMessage =
  "this sampler carries an n x K category offset, and the predicted rows are "
  "not its rows, so their offset cannot be inferred; pass one per predicted "
  "row (an all-zero matrix for the offset-free surface)";
const char* const categoryOffsetNotFiniteMessage =
  "requires every category offset entry to be finite";

void refuseNonFinite(const double* values, size_t count, const char* caller,
                     const char* what) {
  if (values == NULL) return;
  for (size_t i = 0; i < count; ++i)
    if (!std::isfinite(values[i]))
      Rf_error("%s: %s contains non-finite values", caller, what);
}

void refuseSwappedResponse(const bartcore::SamplerBase& sampler,
                           const double* y, const char* caller) {
  bartcore::SamplerShape shape = sampler.shape();
  // support before install: the engine's next latent draw consumes y
  refuseNonFinite(y, shape.numObservations, caller, "response");
  validateResponseSupport(shape.family, shape.numOrdinalThresholds + 1, y,
                          shape.numObservations, caller);
  if (shape.family == bartcore::ResponseFamily::nbinom)
    refuseWeightedCountsOverCap(caller, sampler.weights(), y,
                                shape.numObservations,
                                sampler.shapeParameter(0), shape.drawsShape);
}

// The single-forest test-fit and prediction surface has no meaning on a
// coupling whose amplitudes have no off-sample basis to multiply: the blend
// sum_f dot(a_f, B_f(i,.)) f_f(x_i) is ill-defined off the training rows, so
// the engine would fall back to the bare first forest and silently misreport.
// Reject test data and out-of-sample prediction there; consumers recombine per
// forest via getForestFits + the amplitude glue. Gated on
// testFitsAreDefined rather than the forest count so a multi-forest model
// whose test blend IS defined (multinomial softmax over the K forests'
// totalTestFits) is allowed through; only the couplings that leave the channel
// undefined are refused. External linkage: the flat C API answers the same
// condition on its own predict and test-predictor entries, through the
// predicate below.
bool testFitsAreUndefined(const bartcore::SamplerBase& sampler) {
  bartcore::SamplerShape shape = sampler.shape();
  return shape.numForests >= 2 && !shape.testFitsAreDefined;
}

void refuseUndefinedTestFits(const bartcore::SamplerBase& sampler,
                             const char* caller) {
  if (!testFitsAreUndefined(sampler)) return;
  Rf_error("%s: a sampler of several forests has no combined fit at rows other "
           "than its own; replay the forests separately with $predictForests "
           "and recombine them instead",
           caller);
}

void refuseEmptyTreeStore(const bartcore::SamplerBase& sampler,
                          const char* caller) {
  bartcore::SamplerShape shape = sampler.shape();
  if (shape.savedTreeCapacity > 0 && shape.numSavedDraws == 0)
    Rf_error("%s: the saved-tree store holds no recorded draws; run the "
             "sampler with keepTrees on before reading from it", caller);
}

// A sampler whose residual sd is not a free parameter has none to set:
// Chain::setSigma installs the value unconditionally and the constant-leaf
// draws divide by sigma_ * sigma_, but sigmaIsFixed_ gates off the redraw that
// would correct it, so the value silently rescales every leaf posterior
// precision for the sampler's life. Two structurally pinned cases: a family
// whose sigmaScale() is 1 by the model definition (probit and logistic - the
// mark multinomial gives itself - and the latent-augmented ordinal/nbinom),
// and a heteroscedastic variance forest, which IS the residual variance
// (buildVarianceForest leaves family_ gaussian, so the family test alone would
// miss it). Keyed on the family, NOT on sigmaIsFixed_: a gaussian sampler with
// family = gaussian(sigma = fixed(value)) pins sigma too, and driving it per
// sweep is the supported outer-Gibbs conditioning idiom.
// External linkage: the flat C API answers the same condition on
// dbarts_sampler_setSigma, through the predicate below.
bool sigmaIsPinned(const bartcore::SamplerBase& sampler) {
  bartcore::SamplerShape shape = sampler.shape();
  return shape.hasVarianceForest ||
         (shape.family != bartcore::ResponseFamily::gaussian &&
          shape.family != bartcore::ResponseFamily::aft);
}

void refusePinnedSigmaChange(const bartcore::SamplerBase& sampler,
                             const char* caller) {
  if (!sigmaIsPinned(sampler)) return;
  if (sampler.shape().hasVarianceForest)
    Rf_error("%s: this sampler's variance forest owns the residual scale; "
             "there is no single sigma to set", caller);
  // the only other disjunct, so no second test
  Rf_error("%s: this response family fixes the residual standard deviation "
           "by definition; only gaussian and aft samplers carry a sigma to "
           "set", caller);
}

// The value half of the active-row contract, apart from the engine's
// capability bool: a mask element that is neither 0 nor 1 is recoverable - a
// different mask would have worked - so it raises on both surfaces, leaving
// the engine's false to mean "this family implements no mask" alone. The scan
// is the engine's own (bartcore/chain.hpp), restated here so a surface can
// refuse before the install rather than after it.
void refuseNonBinaryMask(const double* active, size_t numObservations) {
  if (active == NULL) return;
  for (size_t i = 0; i < numObservations; ++i)
    if (active[i] != 0.0 && active[i] != 1.0)
      Rf_error("active rows must be exactly 0 or 1: a fractional value is a "
               "weighted likelihood, which the latent families have no "
               "coherent form for");
}

void validateColumnValues(const bartcore::ColumnStore& store, size_t column,
                          const double* values, size_t numValues) {
  if (!store.isFactor(column)) return;
  // the store's own transaction refuses either kind's off-table value; this
  // fires first so the message names the kind rather than the cut grid
  const char* message =
    store.splitsBySubset(column)
      ? "categorical predictor values must be existing category codes"
      : "ordered factor predictor values must be existing level codes";
  for (size_t i = 0; i < numValues; ++i) {
    if (!store.categoricalValueIsValid(column, values[i]))
      Rf_error("%s", message);
  }
}

// A sparse column's declared reference level is the code its IMPLICIT rows
// take, which only a categorical column has: whatever the container declares,
// the engine reads an ordinal column's implicit rows as the quantized zero, so
// a reference against one is malformed rather than an alternative implicit
// value - and the container's own densification would read that column
// differently from the engine. \p storeTypes is indexed by SOURCE column, so a
// subset mutation passes the types of the columns it names. External linkage:
// promoted to the bridge block so the flat C API's source-shaped entries state
// this rule once rather than restating it.
void refuseCscReferenceAgainstStore(const bartcore::ColumnKind* storeTypes,
                                    const std::int32_t* columnSources,
                                    size_t numColumns, const int* referenceMeta,
                                    size_t numSparseColumns) {
  if (referenceMeta == NULL) return;
  for (size_t j = 0; j < numColumns; ++j) {
    if (columnSources[j] >= 0 ||
        storeTypes[j] == bartcore::ColumnKind::categorical)
      continue;
    size_t source = static_cast<size_t>(~columnSources[j]);
    if (source < numSparseColumns && referenceMeta[source] != NA_INTEGER)
      Rf_error("a sparse predictor column may declare a reference level only "
               "for a categorical predictor");
  }
}

// A designated leaf covariate reads contiguous raw values, which CSC storage
// does not serve. The test-store entrances answer this with setTestData's false
// return; a read-only replay builds no store, so it checks the view itself and
// raises the same text. External linkage: promoted to the bridge block so the
// flat C API's source-shaped entries state this rule once rather than
// restating it.
void refuseSparseLeafCovariate(const bartcore::SamplerShape& shape,
                               const bartcore::PredictorSource& source) {
  for (size_t k = 0; k < shape.numLeafCovariates; ++k)
    if (source.sourceOf(shape.leafCovariateColumns[k]) < 0)
      Rf_error("a leaf covariate column cannot be a sparse test column; "
               "supply it as a dense test column");
}

// Bound a parsed test view's factor codes, over BOTH kinds, against the
// STORE's fixed level counts - the training-side bound the view's author
// cannot see,
// since its own declared K is the caller's, not the sampler's. Covers a
// dense-backed column's slice, a CSC-backed column's stored codes, and the
// reference code its implicit rows read. The container mutation entrances run
// this after parseTestContainer and before any store change: creation-time
// validation is long past there, and setTestData would otherwise quantize an
// unbounded code straight into the test store. Takes the bare view rather
// than the R-side parse it came from, which no header can name. External
// linkage: promoted to the bridge block so the flat C API's source-shaped
// entries state this rule once rather than restating it.
void validateTestContainerAgainstStore(
    const bartcore::ColumnStore& store,
    const bartcore::PredictorSource& view) {
  for (size_t j = 0; j < store.numPredictors; ++j) {
    if (!store.isFactor(j)) continue;
    const char* testMessage = store.splitsBySubset(j)
      ? categoricalTestMessage : orderedFactorTestMessage;
    double bound = static_cast<double>(store.categoryCounts[j]);
    if (view.sourceOf(j) >= 0) {
      refuseInvalidCategoryCodes(rawViewColumn(view, j), view.numRows, bound,
                                 testMessage);
      continue;
    }
    ParsedCscCodes stored = parsedCscCodes(view.cscColumnPointers,
                                           view.cscValues, view.sourceOf(j));
    refuseInvalidCategoryCodes(stored.values, stored.numValues, bound,
                               testMessage);
    double reference = static_cast<double>(view.referenceCodeOf(j));
    refuseInvalidCategoryCodes(&reference, 1, bound, testMessage);
  }
}

// A forest's sd stated where the engine has no unit to read it in, at
// creation and on a later write.
const char* const forestSdUnitMessage =
  "a forest's 'sd' is in the response's units, and this response has no "
  "spread to state one against (its standard deviation is 0); leave 'sd' "
  "out, or give a response that varies";

// A forest as a message names it, as R's forestName does: by its label from
// the forests' record, and by position from 1 where the label is not its own.
std::string forestMessageName(SEXP modelExpr, size_t f) {
  std::string name = "forest " + std::to_string(f + 1);
  SEXP recordsExpr = PROTECT(slotOrNull(modelExpr, "forests"));
  SEXP labelsExpr = Rf_isNewList(recordsExpr) &&
      Rf_xlength(recordsExpr) > static_cast<R_xlen_t>(f)
    ? slotOrNull(VECTOR_ELT(recordsExpr, static_cast<R_xlen_t>(f)), "label")
    : R_NilValue;
  UNPROTECT(1);
  if (!Rf_isString(labelsExpr) || Rf_xlength(labelsExpr) != 1) return name;
  SEXP labelExpr = STRING_ELT(labelsExpr, 0);
  if (labelExpr == NA_STRING) return name;
  std::string label = CHAR(labelExpr);
  if (label.empty() || label == "forest" + std::to_string(f + 1)) return name;
  return "forest \"" + label + "\"";
}

// The refusal of a numeric column with no scale over the rows its default is
// read from, on a forest that states no sd: the engine decides which rows are
// in and what the column holds there, and this words it. The fitting functions
// refuse such a column first, sd stated or not; a sampler assembled by hand
// over a model and a data object reaches this.
std::string basisScaleMessage(SEXP modelExpr,
                              const bartcore::BasisScaleError& error) {
  if (error.totalAtMostOne)
    return forestMessageName(modelExpr, error.forest) +
           " states no sd and the rows its basis is read over carry a total "
           "count of at most 1" +
           (error.fromAllRows
              ? " (every row, read because too few are in the likelihood)"
              : "") +
           ", so there is no standard deviation to take a default from";
  char detail[160];
  if (!std::isnan(error.value))
    std::snprintf(detail, sizeof detail,
                  error.fromAllRows
                    ? "constant (%.15g on every row, read because too few are "
                      "in the likelihood)"
                    : "constant (%.15g on every row in the likelihood)",
                  error.value);
  else
    std::snprintf(detail, sizeof detail,
                  "constant to rounding (its standard deviation is %.2g of "
                  "its largest value)",
                  error.ratio);
  return forestMessageName(modelExpr, error.forest) +
         " states no sd and its basis is " + detail +
         ", so there is no standard deviation to take a default from; a "
         "forest multiplied by a constant is a forest with no basis";
}

// The door a leaf covariate's refused derivation or install came through,
// which the refusal's prefix and remedies follow.
enum class LeafRefusalDoor { creation, setData, setPredictor, joint, fold };

// Where the center and scale a leaf covariate's values break under came from,
// which the refusal's remedy follows: the sampler, which derived or kept
// them; the data's 'standardization' record, at creation or a setData that
// takes it, either of which can take them from the data instead; or the
// record at a setData on a sampler that cannot (gp leaves holding saved
// draws).
enum class LeafConstantsSource { sampler, record, recordOnly };

// A predictor column as a refusal names it: its name on the data object's x,
// quoted, where it has a usable one, or its position from 1. x is a matrix, a
// sparse matrix holding its names in a Dimnames slot, or the mixed
// container, which holds them as columnNames.
std::string predictorColumnLabel(SEXP dataExpr, size_t column) {
  SEXP xExpr = PROTECT(R_do_slot(dataExpr, Rf_install("x")));
  SEXP namesExpr = R_NilValue;
  int numProtected = 1;
  if (Rf_inherits(xExpr, "dbartsMixedMatrix")) {
    namesExpr = rc_getListElement(xExpr, "columnNames");
  } else {
    SEXP dimNamesExpr = PROTECT(Rf_getAttrib(xExpr, R_DimNamesSymbol));
    ++numProtected;
    if (Rf_isNull(dimNamesExpr) && Rf_isS4(xExpr) &&
        R_has_slot(xExpr, Rf_install("Dimnames"))) {
      dimNamesExpr = PROTECT(R_do_slot(xExpr, Rf_install("Dimnames")));
      ++numProtected;
    }
    if (Rf_isNewList(dimNamesExpr) && Rf_xlength(dimNamesExpr) == 2)
      namesExpr = VECTOR_ELT(dimNamesExpr, 1);
  }
  std::string label = "in column " + std::to_string(column + 1);
  if (Rf_isString(namesExpr) &&
      static_cast<size_t>(Rf_xlength(namesExpr)) > column) {
    SEXP nameExpr = STRING_ELT(namesExpr, static_cast<R_xlen_t>(column));
    if (nameExpr != NA_STRING && CHAR(nameExpr)[0] != '\0')
      label = std::string("\"") + CHAR(nameExpr) + "\"";
  }
  UNPROTECT(numProtected);
  return label;
}

// Where the center and scale a leaf covariate's values broke under at
// creation or a setData came from: the data's 'standardization' record, whose
// centers are recordCenters, where the call took it (tookRecord) and it
// states the covariate's as the engine reads it, the sampler otherwise. A
// sampler that cannot take them from the data instead (rederivable false, gp
// leaves holding saved draws) has the record's alone.
static LeafConstantsSource leafConstantsSource(
    bool tookRecord, const std::vector<double>& recordCenters,
    size_t covariate, bool rederivable) {
  if (!tookRecord || covariate >= recordCenters.size() ||
      !bartcore::suppliedCenterStates(recordCenters[covariate]))
    return LeafConstantsSource::sampler;
  return rederivable ? LeafConstantsSource::record
                     : LeafConstantsSource::recordOnly;
}

// The refusal of a leaf covariate's values that do not gather to a finite
// standardized value on every row (bartcore::standardizationBreak): an
// infinite value, a scale a double cannot hold, or a value whose distance
// from the center, divided by the scale, overflows, named with its row from
// 1 except in a fold, whose rows are not the data object's. A fold never
// meets an infinite value, which xbart refuses before any fold is built.
// Where the data's record states the center and scale (source), the remedy
// names the call that takes them from the data instead.
static std::string leafStandardizationBreakMessage(
    const bartcore::LeafStandardizationError& error, const std::string& label,
    bool gp, LeafRefusalDoor door, LeafConstantsSource source) {
  using Reason = bartcore::LeafStandardizationError::Reason;
  std::string prefix;
  switch (door) {
  case LeafRefusalDoor::creation: break;
  case LeafRefusalDoor::setData: prefix = "$setData: "; break;
  case LeafRefusalDoor::setPredictor: prefix = "$setPredictor: "; break;
  case LeafRefusalDoor::joint:
    prefix = "updatePredictorPerObservationJointly(): ";
    break;
  case LeafRefusalDoor::fold: prefix = "in a fold of xbart, "; break;
  }
  std::string row = door == LeafRefusalDoor::fold
    ? std::string()
    : " (row " + std::to_string(error.row + 1) + ")";
  std::string prior = gp ? "gp()" : "linear()";
  std::string what = prefix + "the leaf covariate " + label;
  if (error.reason == Reason::infinite)
    return what + " holds an infinite value" + row + ", which a " +
           (gp ? "gp" : "linear") + " leaf cannot center and scale; drop it " +
           "from " + prior + ", or replace its infinite values";
  std::string rescale = "; drop it from " + prior + ", or ";
  switch (source) {
  case LeafConstantsSource::sampler: rescale += "rescale it"; break;
  case LeafConstantsSource::record:
    rescale += door == LeafRefusalDoor::setData
      ? "pass updateStandardization = TRUE to take its center and scale "
        "from the data"
      : "set the data's 'standardization' record to NULL to take its center "
        "and scale from the data";
    break;
  case LeafConstantsSource::recordOnly:
    rescale += "rescale it; a sampler with gp leaves that holds saved draws "
               "cannot take its center and scale from the data again";
    break;
  }
  if (error.reason == Reason::infiniteScale)
    return what + " holds values whose scale overflows a double" + rescale;
  if (error.reason == Reason::zeroScale)
    return what + " holds values whose scale underflows a double" + rescale;
  return what + " holds a value" + row +
         " whose distance from its center, divided by its scale, overflows a "
         "double" + rescale;
}

// The refusal of a derivation whose rows in the likelihood hold fewer than
// two distinct values of a leaf covariate, or values whose spread is under
// the rounding tolerance: the engine decides which rows are in and what the
// covariate holds there, and this words it, naming the column the data
// object holds it in and, for the tolerance, the test. Values meant to be
// equal are fixed only by dropping the column, and a large offset at the
// limit of storage precision only by recomputing it from its source, as
// subtracting a constant from the stored values restores no digit. Values
// that do not gather to a finite value are worded by
// leafStandardizationBreakMessage, source saying where the center and scale
// they break under came from.
std::string leafStandardizationMessage(
    SEXP dataExpr, const bartcore::LeafStandardizationError& error,
    size_t dataColumn, bool gp, LeafRefusalDoor door,
    LeafConstantsSource source) {
  using Reason = bartcore::LeafStandardizationError::Reason;
  // read first, as it reads R objects, so no string is held across a raise
  std::string label = predictorColumnLabel(dataExpr, dataColumn);
  if (error.reason != Reason::oneValue && error.reason != Reason::noValue &&
      error.reason != Reason::rounding)
    return leafStandardizationBreakMessage(error, label, gp, door, source);
  bool rounding = error.reason == Reason::rounding;
  std::string holds = rounding
    ? "holds values whose spread about their center is under 64 times "
      "machine precision of their size (||z - center|| < 64 * "
      ".Machine$double.eps * ||z||)"
    : error.reason == Reason::oneValue ? "holds one value"
                                       : "holds no observed value";
  std::string what = "the leaf covariate " + label + " " + holds;
  std::string prior = gp ? "gp()" : "linear()";
  std::string remedies =
    gp ? "state its lengthscale in gp(), drop it from gp(), " : "drop it from " +
                                                                  prior + ", ";
  // ends a list that closes on "or change the rows"
  std::string recompute =
    rounding ? "or, if its values truly differ, recompute it from its "
               "source about an origin near its values, "
             : "";
  std::string cannot = ", so its center and scale cannot be taken from them; ";
  if (door == LeafRefusalDoor::fold)
    return "in a fold of xbart, " + what +
           " over the fold's training rows in the likelihood" + cannot +
           remedies + recompute +
           "or change the rows (the weights, subset or n.test)";
  bool oneRow = error.numObservations == 1;
  std::string over =
    error.numRowsIn == 0
      ? (oneRow ? std::string(" over the fit's one observation")
                : " over all " + std::to_string(error.numObservations) +
                    " observations") +
          ", read because too few are in the likelihood"
      : " over the rows in the likelihood (" +
          std::to_string(error.numRowsIn) + " of " +
          std::to_string(error.numObservations) +
          (oneRow ? " observation" : " observations") +
          (error.numRowsIn == 1 || oneRow ? " is in it)" : " are in it)");
  std::string rows = "the weights or subset";
  // changing the rows in cannot help where the data hold one row: the list
  // then ends on what the caller can still do
  if (door == LeafRefusalDoor::setData)
    return "$setData: " + what + over + cannot + remedies +
           (rounding ? "recompute it from its source about an origin "
                       "near its values if its values truly differ, "
                     : "") +
           (oneRow ? "or keep the sampler's with updateStandardization = FALSE"
                   : "change the rows in (" + rows +
                       "), or keep the sampler's with "
                       "updateStandardization = FALSE");
  if (oneRow) {
    std::string closed = remedies + recompute;
    // the list's last comma and its dangling "or" give way to a full stop
    return what + over + cannot + closed.substr(0, closed.size() - 2);
  }
  return what + over + cannot + remedies + recompute +
         "or change the rows in (" + rows + ")";
}

// family resolution: see resolveFamily() above. activeExpr is the active-row
// mask the caller installs once the sampler is built, R_NilValue for none,
// read here only for the rows a numeric column's scale and a leaf
// covariate's standardization are taken over; tooFewUnits says the host
// counted fewer than two of its units in (SamplerOptions::tooFewUnitsIn).
BartcoreHolder* createHolder(SEXP controlExpr, SEXP modelExpr, SEXP dataExpr,
                             const char* familyName, SEXP activeExpr,
                             bool tooFewUnits) {
  BartcoreHolder* holder = nullptr;
  unwindProtect([&, control = ParsedControl{}, data = ParsedData{},
                 model = ParsedModel{},
                 survivalStatus = std::vector<double>{},
                 varianceColumns = std::vector<std::size_t>{},
                 amplitudeSpec = bartcore::AmplitudeSpec{},
                 amplitudeStorage = AmplitudeSpecStorage{},
                 ownedResponse = std::vector<double>{},
                 ownedWeights = std::vector<double>{},
                 ownedOffset = std::vector<double>{},
                 ownedTestOffset = std::vector<double>{},
                 ownedBinomialTrials = std::vector<double>{},
                 leafRefused =
                   std::optional<bartcore::LeafStandardizationError>{},
                 basisRefused = std::optional<bartcore::BasisScaleError>{},
                 moveRecord = MoveRecord{},
                 moveForests = std::vector<bartcore::MoveSettings>{},
                 moveVariance = bartcore::MoveSettings{},
                 rngs = bartcore_bridge::ChainRngs{}]() mutable -> SEXP {
    bool sigmaIsFixed;
    bartcore::ResponseFamily family = parseSamplerSpecification(
      controlExpr, modelExpr, dataExpr, familyName, control, model, data,
      sigmaIsFixed);
    validateCategoricalPredictors(data);
    requireResolvedSigmaEstimate(family, data.sigmaEstimate);

    bartcore::SamplerOptions options =
      optionsFromParsed(control, model, data, modelExpr, sigmaIsFixed);

    // AFT survival status arrives on the data object; the response copies it
    applySurvivalStatus(dataExpr, data.numObservations, family, options,
                        survivalStatus);
    // the heteroscedastic variance forest arrives on the model's variance
    // record; the factory refuses it outside the gaussian and aft families,
    // and outside the plain constant leaf
    applyVarianceRecord(modelExpr, data.numPredictors, options,
                        varianceColumns);
    // opt-in fp32 residual (storage = "single") is v1-scoped to the gaussian
    // PLAIN constant-leaf path; refuse every other model rather than silently
    // ignore the request. The monotone constrained leaf is a distinct
    // (double-only) instantiation the factory dispatches ahead of the fp32
    // branch, so refuse it here too.
    if (options.fp32Residual) {
      bool monotoneActive = false;
      for (std::int8_t d : model.monotoneDirections)
        if (d != 0) { monotoneActive = true; break; }
      if (family != bartcore::ResponseFamily::gaussian ||
          options.numLeafCovariates != 0 || options.gpLeaves || monotoneActive)
        Rf_error("%s", storageSingleUnsupportedMessage);
      if (options.numVarianceTrees > 0)
        Rf_error("storage = \"single\" is not supported with a "
                 "heteroscedastic variance forest");
    }

    // The multi-forest model is selected by the two halves of a spec: the
    // per-forest bases on the data object and the forest records on the
    // model. Cross-check them in BOTH directions, so a half stripped in
    // transit (a model or a data object rebuilt without it) is a loud refusal
    // naming the missing piece rather than a silent single-forest fit.
    // the spec's forests vector owns its storage, so it rides the closure
    // beside the buffers it borrows: the refusals below jump past every local
    bool carriesAmplitudes =
      applyForestRecords(modelExpr, model, data, options.numTrees,
                         amplitudeSpec, amplitudeStorage);
    // the creation mask, read for the rows a forest's scale or a leaf's
    // standardization is taken over, and installed by the caller afterward
    const double* active = nullptr;
    if (!Rf_isNull(activeExpr)) {
      if (!Rf_isReal(activeExpr) ||
          static_cast<size_t>(Rf_xlength(activeExpr)) != data.numObservations)
        Rf_error("the active-row mask must hold one number for each "
                 "observation");
      active = REAL(activeExpr);
    }
    if (carriesAmplitudes && data.bases.empty())
      Rf_error("a basis forest was configured but the data carry no forest "
               "bases");
    if (!carriesAmplitudes && !data.bases.empty())
      Rf_error("the data carry forest bases but no basis forest was "
               "configured; build the sampler through dbarts() or dbartsSpec()");
    if (carriesAmplitudes) {
      refuseUnsupportedAmplitudeComposition(family, model, data, options,
                                            amplitudeSpec);
      amplitudeSpec.family = family;
      if (data.bases.size() != amplitudeSpec.forests.size())
        Rf_error("the data carry %lu forest bases but %lu forests were "
                 "configured",
                 static_cast<unsigned long>(data.bases.size()),
                 static_cast<unsigned long>(amplitudeSpec.forests.size()));
      // the chains COPY every basis at construction, so this row-major
      // transposition need only outlive the build
      applyForestBases(data, amplitudeSpec, amplitudeStorage);
      refuseUnsharedSharer(amplitudeSpec);
      amplitudeSpec.activeRows = active;
    } else {
      options.activeRows = active;
    }
    options.tooFewUnitsIn = tooFewUnits;
    // read whole before anything is created, so a malformed record has
    // nothing to tear down
    parseMoveRecord(moveRecord, controlExpr, modelExpr);

    // COPY-ON-SET (R_interface_bartcore_common.hpp): the engine borrows these
    // for the sampler's lifetime, so it borrows buffers the holder owns rather
    // than the R data object's vectors, and every one is sized to the
    // sampler's own counts here whether the spec fills it or not - which is
    // what leaves a later set a copy into storage that already exists. The
    // vectors are moved into the holder below; a move keeps the buffer, so the
    // pointers installed here stay valid.
    ownedResponse.resize(data.numObservations);
    ownedWeights.resize(data.numObservations);
    ownedOffset.resize(data.numObservations);
    ownedTestOffset.resize(data.numTestObservations);
    const double* y =
      adoptVector(ownedResponse, data.y, data.numObservations);
    const double* weights =
      adoptVector(ownedWeights, data.weights, data.numObservations);
    const double* offset =
      adoptVector(ownedOffset, data.offset, data.numObservations);
    const double* testOffset =
      adoptVector(ownedTestOffset, data.testOffset, data.numTestObservations);
    // a binomial response's trials, borrowed beside its successes in
    // ownedResponse
    if (!data.binomialTrials.empty())
      options.trials = adoptVector(ownedBinomialTrials,
                                   data.binomialTrials.data(),
                                   data.numObservations);

    createChainRngs(rngs, control, options.numChains);

    // dispatches on the leaf model: a linear leaf prior's designated columns
    // select the linear-leaf instantiation, everything else the constant leaf
    // a forest's sd stated against a response with no spread is the caller's
    // to mend, so it is raised in the caller's terms and not as a failure; a
    // refusal is held by the closure and worded once the handlers are left,
    // as the wording reads R objects
    bool sdHasNoUnit = false;
    using OwnedSampler = std::unique_ptr<bartcore::SamplerBase>;
    OwnedSampler sampler =
      createSamplerOrRaise([&]() -> OwnedSampler {
        if (!carriesAmplitudes) {
          try {
            return bartcore::createSampler(
              data.predictors.denseValues, y, data.numObservations,
              data.numPredictors, weights, offset, family,
              data.sigmaEstimate, model.sigmaDf, model.sigmaRawScale, options,
              rngs.data());
          } catch (const bartcore::LeafStandardizationError& error) {
            leafRefused = error;
            return nullptr;
          }
        }
        try {
          return bartcore::createAmplitudeSampler(
            data.predictors.denseValues, y, data.numObservations,
            data.numPredictors, weights, offset, data.sigmaEstimate,
            model.sigmaDf, model.sigmaRawScale, options, amplitudeSpec,
            rngs.data());
        } catch (const bartcore::ForestSdUnitError&) {
          sdHasNoUnit = true;
          return nullptr;
        } catch (const bartcore::BasisScaleError& error) {
          basisRefused = error;
          return nullptr;
        }
      });
    if (sdHasNoUnit) Rf_error("%s", forestSdUnitMessage);
    if (leafRefused)
      throw std::runtime_error(leafStandardizationMessage(
        dataExpr, *leafRefused, leafRefused->column, options.gpLeaves,
        LeafRefusalDoor::creation,
        leafConstantsSource(/*tookRecord=*/true, data.suppliedLeafCenters,
                            leafRefused->covariate, /*rederivable=*/true)));
    if (basisRefused)
      throw std::runtime_error(basisScaleMessage(modelExpr, *basisRefused));
    if (sampler == NULL) {
      // the R surface refuses each of these first, so this is the backstop
      // for a caller of the engine that skips it; the flat C API creates no
      // sampler and never reaches it
      Rf_error("%s",
               carriesAmplitudes
                 ? "invalid forest specification"
                 : "invalid sampler specification: the leaf covariate "
                   "designation is not one the leaf models can take, a "
                   "monotone direction sits on a categorical predictor or "
                   "beside leaf covariates, or a "
                   "variance forest is combined with a family other than "
                   "gaussian or aft, Student-t residuals, leaf covariates, or "
                   "a monotone constraint");
    }
    if (proposalMixIsRefused(sampler->shape().leafModel, model)) {
      sampler.reset();  // a body local, which the raise would leak
      Rf_error("%s", monotoneProposalMixMessage);
    }
    // every forest was built with the control's settings; a record states
    // some forest's own, installed before any run, which is creating with
    // them. Without one nothing is written
    if (const char* refusal = resolveMoveSettings(
          moveForests, moveVariance, moveRecord, sampler->shape())) {
      sampler.reset();  // a body local, which the raise would leak
      Rf_error("%s", refusal);
    }
    if (moveRecord.present)
      installMoveSettings(*sampler, moveForests, moveVariance);

    if (data.numTestObservations > 0) {
      if (data.testIsMixed) {
        // the container's raw is copied into the test store; a leaf covariate
        // that would land on a CSC-backed test column is refused (sparse
        // storage serves no dense raw test covariate)
        if (!installTestContainer(*sampler, data.testContainer)) {
          sampler.reset();  // a body local, which the raise would leak
          Rf_error("a leaf covariate column cannot be a sparse test column; "
                   "supply it as a dense test column");
        }
      } else {
        sampler->setTestPredictors(data.testPredictors.denseValues,
                               data.numTestObservations);
      }
      sampler->setTestOffset(testOffset);
    }

    if (control.verbose)
      printInitialSummary(control, model, data, *sampler, moveForests,
                          moveVariance);

    // owned until the return publishes it, so a throw on the way frees it
    std::unique_ptr<BartcoreHolder> owned(new BartcoreHolder{
      std::move(sampler), std::move(rngs), control.keepTrainingFits});
    // a move keeps each buffer, so the pointers the sampler holds stay valid
    owned->ownedResponse = std::move(ownedResponse);
    owned->ownedWeights = std::move(ownedWeights);
    owned->ownedOffset = std::move(ownedOffset);
    owned->ownedTestOffset = std::move(ownedTestOffset);
    owned->ownedBinomialTrials = std::move(ownedBinomialTrials);
    // one empty per-forest weight slot per forest keeps the engine's
    // pass-through until a caller installs one; nothing else is owned here,
    // since every basis was copied into the chains at construction
    if (carriesAmplitudes)
      owned->ownedForestWeights.resize(owned->sampler->shape().numForests);
    holder = owned.release();
    return R_NilValue;
  });
  return holder;
}

// A multinomial row of count w is w identical rows, PG(w n_i, .) per category:
// the counts must be finite non-negative whole numbers, a 0 a row out of the
// likelihood as a zero-trial row is, and a row of count w > 1 draws no more
// than bartcore::maximumCount units, at w = 1 the row totals' own cap standing.
// Null weights are a no-op; trials are the row totals in force, null to check
// the values alone.
static void refuseMultinomialWeightsOverCap(const double* weights,
                                            size_t n, const int* trials,
                                            const char* caller) {
  if (weights == NULL || trials == NULL) return;
  for (size_t i = 0; i < n; ++i)
    if (weights[i] > 1.0 &&
        weights[i] * static_cast<double>(trials[i]) > bartcore::maximumCount)
      refuseCountOverCap(caller, "multinomial",
                         "'weights' times the 'counts' row totals",
                         "each trial is a Polya-Gamma draw per category per "
                         "sweep");
}

static void enforceMultinomialWeightPolicy(const double* weights, size_t n,
                                           const int* trials,
                                           const char* caller) {
  if (weights == NULL) return;
  for (size_t i = 0; i < n; ++i)
    if (!(weights[i] >= 0.0) || !std::isfinite(weights[i]) ||
        weights[i] != std::floor(weights[i]))
      Rf_error("multinomial weights are observation counts and must be "
               "non-negative whole numbers");
  refuseMultinomialWeightsOverCap(weights, n, trials, caller);
}

// The softmax is invariant to a common per-observation shift, so a data
// object's flat offset points exactly along the null direction and is
// identically inert; the meaningful ones are the n x K category offset and
// its nTest x K test twin. Creation and $setData refuse both alike.
static void refuseMultinomialFlatOffsets(const ParsedData& data) {
  if (data.offset != NULL)
    Rf_error("multinomial (softmax) models do not support a flat offset; the "
             "category offset is an n x K matrix");
  if (data.testOffset != NULL)
    Rf_error("multinomial (softmax) models do not support a flat test "
             "offset; the category test offset is an nTest x K matrix "
             "($setCategoryTestOffset)");
}

// The parse and validation both multinomial entries share: parse the sampler
// spec, refuse the response combinations the single-trial softmax cannot carry
// (an offset, a test offset, a mixed test store), and require
// dense predictors and K >= 2. Runs before any rng is created, so a refusal
// needs no cleanup. The predictors ride the data object; the data's response
// is ignored (the counts are the response, borrowed separately).
static void parseMultinomialData(SEXP controlExpr, SEXP modelExpr,
                                 SEXP dataExpr, ParsedControl& control,
                                 ParsedModel& model, ParsedData& data,
                                 bool& sigmaIsFixed, size_t numCategories) {
  // case weights are counts, their values held to the count rule ahead of the
  // shared parse, whose policy would state the gaussian one; the product with
  // the trials is capped once those are known
  parseData(data, dataExpr);
  enforceMultinomialWeightPolicy(data.weights, data.numObservations, NULL,
                                 "sampler creation");
  parseSamplerSpecification(controlExpr, modelExpr, dataExpr, "", control, model,
                            data, sigmaIsFixed);
  // the shared parse reads the weights again; the engine is handed none where
  // they are all ones
  dropUnitWeights(data);
  validateCategoricalPredictors(data);
  if (!data.predictors.isDenseColumnar())
    Rf_error("multinomial requires dense predictors");
  refuseMultinomialFlatOffsets(data);
  if (data.numTestObservations > 0 && data.testIsMixed)
    Rf_error("multinomial (softmax) models require a dense test matrix");
  if (numCategories < 2)
    Rf_error("multinomial requires at least two categories");
}

// Builds the K-forest multinomial sampler shared by both entries: sizes the
// options, creates the per-chain rngs, builds the sampler from the count-native
// spec, and sets the test predictors and their offset. counts is the borrowed
// category-major n x K matrix and trials the per-observation trial counts; both
// the label entry (one-hot, unit trials) and the count entry route through here
// so their draw streams are the one code path. offset is the borrowed n x K
// category offset in the same layout, or null, and testOffset its nTest x K
// test twin. Leaf-scale and k follow the multinomial calibration, not the host
// leaf prior (a gaussian default).
static std::unique_ptr<bartcore::SamplerBase> buildMultinomialSampler(
    const ParsedControl& control, const ParsedModel& model,
    const ParsedData& data, SEXP modelExpr, bool sigmaIsFixed,
    size_t numCategories, const int* counts, const int* trials,
    const double* weights, const double* offset, const double* testOffset,
    bartcore_bridge::ChainRngs& rngs) {
  bartcore::SamplerOptions options =
    optionsFromParsed(control, model, data, modelExpr, sigmaIsFixed);
  if (options.fp32Residual)
    Rf_error("%s", storageSingleUnsupportedMessage);
  // the K category forests take their leaf scale from the softmax calibration
  // map below, never from the host leaf prior, so a named calibration has
  // nowhere to land; refuse it rather than drop it. This is the first
  // leaf-scale-class refusal on this path - the host's own leaf.scale is
  // deliberately not read, and carries a gaussian default no user chose.
  if (std::isfinite(model.namedSd))
    Rf_error("a multinomial forest does not support a named leaf-prior sd; "
             "its leaf scale comes from the softmax calibration map");
  createChainRngs(rngs, control, options.numChains);

  bartcore::MultinomialSpec spec;
  spec.numCategories = numCategories;
  spec.counts = counts;
  spec.trials = trials;
  spec.weights = weights;
  // borrowed for the sampler's lifetime, as the counts are; the caller owns the
  // buffer and the combiner reads it every sweep
  spec.offset = offset;
  // the K=2 pairwise-log-odds anchor (pi*sqrt(3)/sqrt(2)) and the host k; the
  // host leaf scale (a gaussian default) is deliberately not read here
  spec.k = model.k;
  spec.forest.numTrees = options.numTrees;
  spec.forest.base = model.base;
  spec.forest.power = model.power;
  spec.forest.birthOrDeathProbability = model.birthOrDeathProbability;
  spec.forest.swapProbability = model.swapProbability;
  spec.forest.changeProbability = model.changeProbability;
  spec.forest.perturbProbability = model.perturbProbability;
  spec.forest.perturbWidth = model.perturbWidth;
  spec.forest.ruleGibbsProbability = model.ruleGibbsProbability;
  spec.forest.birthProbability = model.birthProbability;
  // the column restriction, interactions() and blocks() apply to every
  // category forest; optionsFromParsed already checked the block tree counts
  // against the tree count
  spec.forest.columns = options.forestColumns;
  spec.forest.numColumns = options.numForestColumns;
  spec.forest.interactionMaxOrder = options.interactionMaxOrder;
  spec.forest.interactionForbiddenPairs = options.interactionForbiddenPairs;
  spec.forest.interactionNumForbiddenPairs =
    options.interactionNumForbiddenPairs;
  spec.forest.numBlocks = options.numBlocks;
  spec.forest.blockOfColumn = options.blockOfColumn;
  spec.forest.blockTreeCounts = options.blockTreeCounts;

  std::unique_ptr<bartcore::SamplerBase> sampler =
    createSamplerOrRaise([&]() {
      return bartcore::createMultinomialSampler(data.predictors.denseValues,
                                                data.numObservations,
                                                data.numPredictors, options,
                                                spec, rngs.data());
    });
  // the factory returns null on a composition it cannot build - a variance
  // forest, whose precision channel the softmax's own augmentation owns, or a
  // monotone constraint, which its constant leaf does not honor. Storing that
  // unchecked would hand back a live external pointer wrapping a null sampler,
  // which every entry dereferences. The R surface refuses both first; this is
  // the backstop for the callers that reach here without one.
  if (sampler == NULL) {
    Rf_error("a multinomial (softmax) model does not support a "
             "heteroscedastic variance forest or a monotone constraint");
  }
  if (proposalMixIsRefused(sampler->shape().leafModel, model)) {
    sampler.reset();  // a body local, which the raise would leak
    Rf_error("%s", monotoneProposalMixMessage);
  }

  // test-at-creation: the K forests each accumulate their own totalTestFits in
  // the sweep, and storeSample blends them into the K softmax test
  // probabilities (chain testFitsAreDefined() is true). buildTest copies the
  // dense test values, so nothing is pinned; parseMultinomialData ruled out the
  // host object's FLAT test offset (the softmax's null direction) and a mixed
  // test store. The category test offset installs after the rows it describes.
  if (data.numTestObservations > 0) {
    sampler->setTestPredictors(data.testPredictors.denseValues,
                               data.numTestObservations);
    if (testOffset != NULL) sampler->setCategoryTestOffset(testOffset);
  }
  return sampler;
}

// The per-row trial totals n_i = sum_k Y_ik of a category-major n x K count
// matrix, the rule creation and $setResponse share: every count non-negative
// (NA_INTEGER is INT_MIN, so this catches NA too), and every total no larger
// than bartcore::maximumCount, since a row costs n_i Polya-Gamma draws per
// category per sweep. The bound also keeps the int totals the combiner's draw
// loop counts in from overflowing.
static void sumMultinomialTrials(const std::vector<int>& counts, size_t n,
                                 size_t numCategories, std::vector<int>& trials,
                                 const char* caller) {
  trials.assign(n, 0);
  for (size_t k = 0; k < numCategories; ++k)
    for (size_t i = 0; i < n; ++i) {
      int y = counts[k * n + i];
      if (y < 0) Rf_error("multinomial counts must be non-negative");
      if (static_cast<double>(trials[i]) + y > bartcore::maximumCount)
        refuseCountOverCap(caller, "multinomial", "'counts' row totals",
                           "each trial is a Polya-Gamma draw per category per "
                           "sweep");
      trials[i] += y;
    }
}

// The n x K count matrix at countsExpr, copied category-major into counts, its
// trials summed into trials (sumMultinomialTrials): the one parse creation,
// $setResponse and $setData share. The strict integer TYPE is kept rather
// than a value test, since a double matrix of whole numbers is still the wrong
// buffer to borrow (NA_INTEGER is INT_MIN, so the trials' sign test catches
// NA). Both DIMENSIONS are checked: a transposed matrix has exactly n*K
// entries and would place every count in the wrong cell, and a narrower one
// would be read past its end. K is the matrix's own column count at creation
// and the sampler's at a swap. The refusal reports the matrix's actual shape,
// which is what tells a caller that theirs is transposed.
static void parseMultinomialCounts(SEXP countsExpr, size_t n, size_t K,
                                   std::vector<int>& counts,
                                   std::vector<int>& trials,
                                   const char* caller) {
  // dims is an attribute of the rooted countsExpr, so the PROTECT is
  // redundant to that rooting and is what the PROTECT-balance analyzer reads
  SEXP dimsExpr = PROTECT(Rf_getAttrib(countsExpr, R_DimSymbol));
  bool isMatrix = Rf_isInteger(countsExpr) && Rf_xlength(dimsExpr) == 2;
  int numRowsGiven = isMatrix ? INTEGER(dimsExpr)[0] : 0;
  int numColumnsGiven = isMatrix ? INTEGER(dimsExpr)[1] : 0;
  UNPROTECT(1);
  if (!isMatrix)
    Rf_error("%s: multinomial counts must be an n x K integer matrix",
             caller);
  if (static_cast<size_t>(numRowsGiven) != n ||
      static_cast<size_t>(numColumnsGiven) != K)
    Rf_error("%s: multinomial counts must be an integer matrix of %lu "
             "observations x %lu categories, and the matrix is %d x %d",
             caller, static_cast<unsigned long>(n),
             static_cast<unsigned long>(K), numRowsGiven, numColumnsGiven);
  const int* src = INTEGER(countsExpr);
  counts.assign(src, src + n * K);
  sumMultinomialTrials(counts, n, K, trials, caller);
}

// A K-forest multinomial (softmax) sampler over a GROUPED-COUNT response: Y is
// an n x K nonnegative integer matrix, category-major (R column-major = the
// combiner's counts_ layout, so the buffer copies directly), and the trials
// n_i = sum_k Y_ik are >= 0. A row with n_i = 0 is accepted and enters no
// likelihood: the combiner composes it into its effective mask. Same engine as
// the label entry, count-native. categoryOffsetExpr is the optional n x K
// category offset (null for none) and categoryTestOffsetExpr its optional
// nTest x K test twin, which requires test rows to describe.
//
// numCategories is taken as a value rather than an expression because it is
// the count matrix's own column count, read by the one caller
// (createMultinomialDataHolder) off countsExpr's dim attribute before this
// is reached - so it is already known to match and needs no re-check here.
BartcoreHolder* createMultinomialCountsHolder(SEXP controlExpr, SEXP modelExpr,
                                              SEXP dataExpr, SEXP countsExpr,
                                              size_t numCategories,
                                              SEXP categoryOffsetExpr,
                                              SEXP categoryTestOffsetExpr) {
  BartcoreHolder* holder = nullptr;
  unwindProtect([&, control = ParsedControl{}, data = ParsedData{},
                 model = ParsedModel{}, rngs = bartcore_bridge::ChainRngs{},
                 counts = std::vector<int>{}, trials = std::vector<int>{},
                 weights = std::vector<double>{},
                 offset = std::vector<double>{},
                 testOffset = std::vector<double>{},
                 moveRecord = MoveRecord{},
                 moveForests = std::vector<bartcore::MoveSettings>{},
                 moveVariance = bartcore::MoveSettings{}]() mutable -> SEXP {
    bool sigmaIsFixed;
    parseMultinomialData(controlExpr, modelExpr, dataExpr, control, model, data,
                         sigmaIsFixed, numCategories);
    parseMoveRecord(moveRecord, controlExpr, modelExpr);

    size_t n = data.numObservations;
    parseMultinomialCounts(countsExpr, n, numCategories, counts, trials,
                           "sampler creation");
    enforceMultinomialWeightPolicy(data.weights, n, trials.data(),
                                   "sampler creation");
    // sized whether or not the data carry weights, so a later set copies into
    // storage that exists (COPY-ON-SET)
    weights.resize(n);
    const double* ownedWeights = adoptVector(weights, data.weights, n);
    parseCategoryOffset(categoryOffsetExpr, n, numCategories, offset,
                        "multinomial category offset");
    parseCategoryTestOffset(categoryTestOffsetExpr, data.numTestObservations,
                            numCategories, testOffset,
                            "multinomial category test offset");

    std::unique_ptr<bartcore::SamplerBase> sampler = buildMultinomialSampler(
      control, model, data, modelExpr, sigmaIsFixed, numCategories,
      counts.data(), trials.data(), ownedWeights,
      offset.empty() ? NULL : offset.data(),
      testOffset.empty() ? NULL : testOffset.data(), rngs);
    // the one entry a multinomial record holds sets every category forest,
    // installed before any run
    if (const char* refusal = resolveMoveSettings(
          moveForests, moveVariance, moveRecord, sampler->shape())) {
      sampler.reset();  // a body local, which the raise would leak
      Rf_error("%s", refusal);
    }
    if (moveRecord.present)
      installMoveSettings(*sampler, moveForests, moveVariance);

    // owned until the return publishes it, so a throw on the way frees it
    std::unique_ptr<BartcoreHolder> owned(new BartcoreHolder{
      std::move(sampler), std::move(rngs), control.keepTrainingFits});
    // moving keeps the buffers, so the combiner's borrowed counts/trials and
    // both category offsets stay valid
    owned->ownedCounts = std::move(counts);
    owned->ownedTrials = std::move(trials);
    owned->ownedWeights = std::move(weights);
    owned->ownedCategoryOffset = std::move(offset);
    owned->ownedCategoryTestOffset = std::move(testOffset);
    holder = owned.release();
    return R_NilValue;
  });
  return holder;
}

/// Reads a data-object slot whose class union admits NULL, returning
/// R_NilValue for an unset one. An S4 slot holding NULL reads back as the null
/// SYMBOL rather than as R_NilValue, which every "is this absent" test must
/// therefore ask rc_isS4Null about first.
SEXP readNullableSlot(SEXP objectExpr, const char* name) {
  SEXP slotExpr = Rf_getAttrib(objectExpr, Rf_install(name));
  return rc_isS4Null(slotExpr) ? R_NilValue : slotExpr;
}

/// The PUBLIC spec route's multinomial creation: the count response and
/// both category offsets ride the data object's own
/// slots rather than arriving beside it, so a sampler re-created from its own
/// (control, model, data) triple - which is what getPointer does after a save
/// and load, and what setState does on a dead pointer - finds them exactly
/// where creation found them, with no R-side mirroring to keep in step. K is
/// the count matrix's own column count; no control attribute carries it. An
/// object serialized before the slots existed reads them as null, which is
/// what routes it to the ordinary single-forest path instead of here.
BartcoreHolder* createMultinomialDataHolder(SEXP controlExpr, SEXP modelExpr,
                                            SEXP dataExpr) {
  // an unset slot of a NULL class union reads back as the S4 null SYMBOL, not
  // as R_NilValue, so every read here is normalized the way parseData
  // normalizes 'offset' and 'weights'
  SEXP countsExpr = PROTECT(readNullableSlot(dataExpr, "counts"));
  if (Rf_isNull(countsExpr))
    Rf_error("family \"multinomial\" requires a data object carrying an "
             "n x K count matrix");
  SEXP dimsExpr = Rf_getAttrib(countsExpr, R_DimSymbol);
  if (!Rf_isInteger(countsExpr) || Rf_xlength(dimsExpr) != 2)
    Rf_error("multinomial counts must be an n x K integer matrix");
  size_t numCategories = static_cast<size_t>(INTEGER(dimsExpr)[1]);
  // a slot read allocates its own symbol, so each is landed and pinned in
  // turn rather than left an unordered argument of the call below. Every
  // one of these is an attribute of the rooted data object, so the pinning
  // is redundant to that rooting and is what the PROTECT-balance analyzer
  // reads; a refusal above longjmps past it
  SEXP offsetExpr = PROTECT(readNullableSlot(dataExpr, "offset.category"));
  SEXP testOffsetExpr =
    PROTECT(readNullableSlot(dataExpr, "offset.category.test"));
  BartcoreHolder* holder =
    createMultinomialCountsHolder(controlExpr, modelExpr, dataExpr, countsExpr,
                                  numCategories, offsetExpr, testOffsetExpr);
  UNPROTECT(3);
  return holder;
}

/// Warm start: seed the sampler's live forests from a donor "bartcoreState"
/// over the same predictors. samplesExpr, when non-null, maps each chain to a
/// 1-based donor-sample index; NULL spreads chains across the donor pool.
/// mapsExpr is NULL, the donor's columns read by position, or the list R's
/// warmStartMaps builds, which matches them by name (DonorMaps).
/// currentPredictors and force are Sampler::installForests's. Returns whether
/// the donor went in, false being an unforced call's decline, and then
/// fills reportExpr, the list bartcore_installForests allocates, from the
/// third element on. Raises R errors on malformed states or an incompatible
/// donor, and allocates nothing in R. Declared here because its one caller
/// precedes the state readers it is defined among.
bool installForests(bartcore::SamplerBase& sampler, SEXP donorStateExpr,
                    SEXP samplesExpr, SEXP mapsExpr,
                    const double* currentPredictors, bool force,
                    SEXP reportExpr);

// A predictor update through the engine, a leaf covariate's values it
// refuses (Sampler::runPredictorTransaction) held in \p refused, the caller's
// closure's, and worded once the handler is left, as the wording reads
// dataExpr, the sampler's data object, at the $setPredictor door; thrown for
// the entry's guard to raise once the frames beneath have unwound.
template <typename Update>
bartcore::PredictorUpdateResult predictorUpdateOrRefuse(
    const BartcoreHolder& holder, SEXP dataExpr,
    std::optional<bartcore::LeafStandardizationError>& refused,
    Update update) {
  try {
    return update();
  } catch (const bartcore::LeafStandardizationError& error) {
    refused = error;
  }
  throw std::runtime_error(leafStandardizationMessage(
    dataExpr, *refused, refused->column,
    holder.sampler->shape().usesFunctionLeaves, LeafRefusalDoor::setPredictor,
    LeafConstantsSource::sampler));
}

} // namespace bartcore_bridge

extern "C" {

// The refusal of an infinite value in a leaf covariate, predictor column
// columnExpr of dataExpr at row rowExpr (both from 1), worded as the engine's
// is at creation, so the R check ahead of any sigma estimate and the engine's
// backstop read the same.
SEXP bartcore_leafCovariateInfiniteMessage(SEXP dataExpr, SEXP columnExpr,
                                           SEXP rowExpr, SEXP gpExpr) {
  bartcore::StandardizationBreak broken;
  broken.kind = bartcore::StandardizationBreak::Kind::infinite;
  broken.row = static_cast<size_t>(Rf_asInteger(rowExpr) - 1);
  size_t column = static_cast<size_t>(Rf_asInteger(columnExpr) - 1);
  bartcore::LeafStandardizationError error(0, column, 0, broken);
  std::string message = bartcore_bridge::leafStandardizationMessage(
    dataExpr, error, column, Rf_asLogical(gpExpr) == TRUE,
    bartcore_bridge::LeafRefusalDoor::creation,
    bartcore_bridge::LeafConstantsSource::sampler);
  return Rf_mkString(message.c_str());
}

// The external pointer's protection slot holds the R vectors a CSC build
// borrows (pinBorrowedSlices); the setters copy what they are handed into
// holder-owned buffers. family is as createHolder's.
// tooFewUnitsExpr, TRUE or NULL, is the host's count of its units in the
// likelihood, fewer than two (SamplerOptions::tooFewUnitsIn).
SEXP bartcore_create(SEXP controlExpr, SEXP modelExpr, SEXP dataExpr,
                     SEXP familyExpr, SEXP activeExpr, SEXP tooFewUnitsExpr) {
  const char* familyName =
    Rf_isNull(familyExpr) ? "" : CHAR(STRING_ELT(familyExpr, 0));
  // The multinomial (softmax) family is the one whose response is not the data
  // object's y - it is the n x K count matrix beside it - so it takes its own
  // factory rather than a ResponseModel resolveFamily could name. Dispatched
  // here, at the single creation entry every R-level route reaches, so a
  // sampler re-created from its own triple after a save and load comes back as
  // the same K-forest engine.
  if (std::strcmp(familyName, "multinomial") == 0)
    return createExternalHolder(dataExpr, [&]() {
      return bartcore_bridge::createMultinomialDataHolder(controlExpr,
                                                          modelExpr, dataExpr);
    });
  return createExternalHolder(dataExpr, [&]() {
    return bartcore_bridge::createHolder(
      controlExpr, modelExpr, dataExpr, familyName, activeExpr,
      !Rf_isNull(tooFewUnitsExpr) && Rf_asLogical(tooFewUnitsExpr) == TRUE);
  });
}

// Builds the two-layer store (cuts + codes) once for sharing across
// row-subset samplers: control contributes the layout's density threshold,
// data contributes x, the column types, n.cuts, the quantile rule and any grid
// it records.
// Internal, with no serialization.
SEXP bartcore_createDataHandle(SEXP controlExpr, SEXP dataExpr,
                               SEXP leafCovariateColumnsExpr) {
  return unwindProtect([&, control = ParsedControl{}, data = ParsedData{},
                        gatherColumns =
                          std::vector<size_t>{}]() mutable -> SEXP {
    parseControl(control, controlExpr);
    parseData(data, dataExpr);
    validateCategoricalPredictors(data);

    // 1-based indices of the columns whose raw values a view's leaf model will
    // read, or NULL for none. The handle serves views whose leaf specs are
    // unknown at creation, so the caller declares the union its views need; an
    // undeclared column is left ungathered and its view designation refused
    // downstream (rawColumn null).
    if (!Rf_isNull(leafCovariateColumnsExpr)) {
      if (!Rf_isInteger(leafCovariateColumnsExpr))
        Rf_error("leaf covariate columns must be an integer vector or NULL");
      R_xlen_t numGather = Rf_xlength(leafCovariateColumnsExpr);
      gatherColumns.resize(static_cast<size_t>(numGather));
      for (R_xlen_t j = 0; j < numGather; ++j) {
        int column = INTEGER(leafCovariateColumnsExpr)[j];
        if (column < 1 || static_cast<size_t>(column) > data.numPredictors)
          Rf_error("leaf covariate column out of range");
        gatherColumns[static_cast<size_t>(j)] = static_cast<size_t>(column - 1);
      }
    }

    // the pointer and its finalizer before the store, so no allocation runs
    // while a raw pointer alone holds it (createExternalHolder)
    SEXP result = PROTECT(R_MakeExternalPtr(NULL, R_NilValue, dataExpr));
    R_RegisterCFinalizerEx(result, dataHandleFinalizer,
                           static_cast<Rboolean>(FALSE));
    // owned until published, so a build that throws frees it as it unwinds;
    // emptied by hand before the refusal's raise, which runs no destructor
    auto handle = std::make_unique<bartcore::ColumnStore>();
    // the layout choice is read at build, so it is set before it
    handle->sparseDensityCutoff = control.sparseDensityThreshold;
    // the build decides which of the declared columns it must own a copy of:
    // a mapped build already serves its real-valued dense-backed columns from
    // its own block and takes only the factor ones, and a CSC-backed column
    // is left ungathered on either build
    // validateCategoricalPredictors bounds every level code and count above,
    // so this is the backstop rather than the gate; a discarded refusal would
    // publish a store whose later columns carry no grid and no codes
    if (!handle->build(data.predictors, data.maxNumCuts.data(), 0,
                       data.useQuantiles,
                       gatherColumns.empty() ? NULL : gatherColumns.data(),
                       gatherColumns.size(), suppliedCutGridOf(data))) {
      handle.reset();
      Rf_error("a predictor column holds a level code the store cannot "
               "represent");
    }

    R_SetExternalPtrAddr(result, handle.release());
    UNPROTECT(1);
    return result;
  });
}

// A sampler over a row-subset view of a data handle: the view copies the
// handle's cut grid and gathers the subset's codes, so folds bin
// identically to the full data. dataExpr is the full data object the
// handle was built from; the response vectors are sliced here by the
// 1-based trainRows and owned by the holder, and a test offset is gathered
// from the regular offset at testRows (xbart's fold semantics). The result
// refuses the raw-x mutation surface (setPredictor and friends, setData,
// setCutPoints, setState).
SEXP bartcore_createFromHandle(SEXP controlExpr, SEXP modelExpr,
                               SEXP dataExpr, SEXP handleExpr,
                               SEXP trainRowsExpr, SEXP testRowsExpr,
                               SEXP familyExpr, SEXP columnsExpr) {
  const bartcore::ColumnStore& parent = dataHandleFromExpression(handleExpr);
  const char* familyName =
    Rf_isNull(familyExpr) ? "" : CHAR(STRING_ELT(familyExpr, 0));

  return unwindProtect([&, control = ParsedControl{}, data = ParsedData{},
                        model = ParsedModel{},
                        trainRows = std::vector<size_t>{},
                        testRows = std::vector<size_t>{},
                        response = std::vector<double>{},
                        trials = std::vector<double>{},
                        weights = std::vector<double>{},
                        offset = std::vector<double>{},
                        testOffset = std::vector<double>{},
                        store = bartcore::ColumnStore{},
                        columns = std::vector<size_t>{},
                        viewLeafCovariates = std::vector<size_t>{},
                        leafRefused =
                          std::optional<bartcore::LeafStandardizationError>{},
                        rngs = bartcore_bridge::ChainRngs{}]() mutable -> SEXP {
    // the pointer and its finalizer before anything is owned, so no
    // allocation runs while a frame local holds the sampler or the holder
    // (createExternalHolder); the protection slot stays empty, a fold's store
    // being a gathered copy of the handle's that points into no R vector
    SEXP protExpr = PROTECT(Rf_allocVector(VECSXP, PROT_COUNT));
    SEXP result = PROTECT(R_MakeExternalPtr(NULL, R_NilValue, protExpr));
    R_RegisterCFinalizerEx(result, holderFinalizer,
                           static_cast<Rboolean>(FALSE));

    // xbart's folds state no forest of their own, and no door hands them a
    // model that does
    if (modelStatesMoves(modelExpr))
      Rf_error("a sampler over a data handle takes no per-forest move "
               "settings; give them to the control instead");
    bool sigmaIsFixed;
    bartcore::ResponseFamily family = parseSamplerSpecification(
      controlExpr, modelExpr, dataExpr, familyName, control, model, data,
      sigmaIsFixed);
    requireResolvedSigmaEstimate(family, data.sigmaEstimate);
    // a fold's leaf takes its constants from the handle's data, whatever the
    // object records (dec-B304)
    data.suppliedLeafCenters.clear();
    data.suppliedLeafScales.clear();
    data.suppliedLeafLengthscales.clear();

    if (data.numObservations != parent.numObservations ||
        data.numPredictors != parent.numPredictors)
      Rf_error("data does not match the shape the handle was built from");

    if (!Rf_isInteger(trainRowsExpr) || Rf_xlength(trainRowsExpr) == 0)
      Rf_error("'trainRows' must be a non-empty integer vector");
    if (!Rf_isNull(testRowsExpr) && !Rf_isInteger(testRowsExpr))
      Rf_error("'testRows' must be an integer vector or NULL");
    size_t numTrainRows = static_cast<size_t>(Rf_xlength(trainRowsExpr));
    size_t numTestRows = Rf_isNull(testRowsExpr)
      ? 0 : static_cast<size_t>(Rf_xlength(testRowsExpr));

    trainRows.resize(numTrainRows);
    testRows.resize(numTestRows);
    for (size_t i = 0; i < numTrainRows; ++i) {
      int row = INTEGER(trainRowsExpr)[i];
      if (row < 1 || static_cast<size_t>(row) > parent.numObservations)
        Rf_error("train row out of range");
      trainRows[i] = static_cast<size_t>(row - 1);
    }
    for (size_t i = 0; i < numTestRows; ++i) {
      int row = INTEGER(testRowsExpr)[i];
      if (row < 1 || static_cast<size_t>(row) > parent.numObservations)
        Rf_error("test row out of range");
      testRows[i] = static_cast<size_t>(row - 1);
    }

    response.resize(numTrainRows);
    for (size_t i = 0; i < numTrainRows; ++i)
      response[i] = data.y[trainRows[i]];
    // a binomial response's trials follow its successes onto the fold
    if (!data.binomialTrials.empty()) {
      trials.resize(numTrainRows);
      for (size_t i = 0; i < numTrainRows; ++i)
        trials[i] = data.binomialTrials[trainRows[i]];
    }
    if (data.weights != NULL) {
      weights.resize(numTrainRows);
      for (size_t i = 0; i < numTrainRows; ++i)
        weights[i] = data.weights[trainRows[i]];
    }
    if (data.offset != NULL) {
      offset.resize(numTrainRows);
      for (size_t i = 0; i < numTrainRows; ++i)
        offset[i] = data.offset[trainRows[i]];
      if (numTestRows > 0) {
        testOffset.resize(numTestRows);
        for (size_t i = 0; i < numTestRows; ++i)
          testOffset[i] = data.offset[testRows[i]];
      }
    }

    // an optional column subset: 1-based indices into the handle's columns,
    // or NULL for the full set. The view spans only these, binning each
    // identically to the parent. Consumed at construction, so the buffer need
    // only outlive the sampler build.
    if (!Rf_isNull(columnsExpr)) {
      if (!Rf_isInteger(columnsExpr) || Rf_xlength(columnsExpr) == 0)
        Rf_error("view columns must be a non-empty integer vector or NULL");
      R_xlen_t numColumns = Rf_xlength(columnsExpr);
      columns.resize(static_cast<size_t>(numColumns));
      for (R_xlen_t j = 0; j < numColumns; ++j) {
        int column = INTEGER(columnsExpr)[j];
        if (column < 1 || static_cast<size_t>(column) > parent.numPredictors)
          Rf_error("view column out of range");
        columns[static_cast<size_t>(j)] = static_cast<size_t>(column - 1);
      }
    }
    // a forest's column restriction addresses the handle's columns, which a
    // column subset renumbers
    if (!columns.empty() && !model.forestColumns.empty())
      Rf_error("a column-subset view does not support a column-restricted "
               "forest");

    // leaf covariates address the view's own columns; translate the
    // parent-space designation onto the subset (identity for a full-span view)
    const size_t* gatherColumns = model.leafCovariateColumns.empty()
      ? NULL : model.leafCovariateColumns.data();
    size_t numGatherColumns = model.leafCovariateColumns.size();
    if (!columns.empty() && numGatherColumns > 0) {
      viewLeafCovariates.reserve(numGatherColumns);
      for (size_t parentColumn : model.leafCovariateColumns) {
        size_t viewColumn = columns.size();
        for (size_t j = 0; j < columns.size(); ++j)
          if (columns[j] == parentColumn) { viewColumn = j; break; }
        if (viewColumn == columns.size())
          Rf_error("leaf covariate column absent from the view's columns");
        viewLeafCovariates.push_back(viewColumn);
      }
      gatherColumns = viewLeafCovariates.data();
      numGatherColumns = viewLeafCovariates.size();
    }

    // a linear or gp leaf prior's designated columns have the view gather
    // their raw values, which the fold's leaf standardizes over its own rows
    store.buildFromParent(parent, trainRows.data(), numTrainRows,
                          testRows.data(), numTestRows, gatherColumns,
                          numGatherColumns,
                          columns.empty() ? NULL : columns.data(),
                          columns.size());
    // the record is over the handle's columns; the view's flags are read
    // from its own rows, and take the record's on the columns it spans
    for (size_t j = 0; !data.missingSeen.empty() && j < store.numPredictors;
         ++j)
      store.hasMissing[j] |=
        data.missingSeen[columns.empty() ? j : columns[j]];

    bartcore::SamplerOptions options =
      optionsFromParsed(control, model, data, modelExpr, sigmaIsFixed);
    if (!viewLeafCovariates.empty()) {
      options.leafCovariateColumns = viewLeafCovariates.data();
      options.numLeafCovariates = viewLeafCovariates.size();
    }
    if (!trials.empty()) options.trials = trials.data();
    // the store-view factory keeps the fp64 residual (fp32 is minted only by
    // createSampler's gaussian constant-leaf branch); refuse rather than
    // silently ignore a "single" request
    if (options.fp32Residual)
      Rf_error("storage = \"single\" is not supported for this sampler");
    createChainRngs(rngs, control, options.numChains);

    std::unique_ptr<bartcore::SamplerBase> sampler =
      createSamplerOrRaise([&]() -> std::unique_ptr<bartcore::SamplerBase> {
        try {
          return bartcore::createSamplerOverStore(
            std::move(store), response.data(),
            data.weights != NULL ? weights.data() : NULL,
            data.offset != NULL ? offset.data() : NULL, family,
            data.sigmaEstimate, model.sigmaDf, model.sigmaRawScale, options,
            rngs.data());
        } catch (const bartcore::LeafStandardizationError& error) {
          leafRefused = error;
          return nullptr;
        }
      });
    // worded once the handlers are left, as the wording reads the data
    // object, in the view's column as the data object holds it
    if (leafRefused)
      throw std::runtime_error(bartcore_bridge::leafStandardizationMessage(
        dataExpr, *leafRefused,
        columns.empty() ? leafRefused->column : columns[leafRefused->column],
        options.gpLeaves, bartcore_bridge::LeafRefusalDoor::fold,
        bartcore_bridge::LeafConstantsSource::sampler));
    if (sampler == NULL) {
      // R-side resolution validates column legality and the composition
      // first, so what lands here from R is a covariate the handle did not
      // gather raw for at creation; another caller of the engine may also
      // reach it with a composition the view's factory refuses
      Rf_error("invalid fold specification: either a leaf covariate column "
               "is not among those the data handle was told to gather raw "
               "values for at creation, or the fold's sampler cannot take the "
               "composition: a monotone constraint, trials outside the "
               "logistic family, or a variance forest combined with a family "
               "other than gaussian or aft, Student-t residuals, or leaf "
               "covariates");
    }

    // owned until the pointer publishes it, so a throw on the way frees it
    std::unique_ptr<BartcoreHolder> owned(new BartcoreHolder{
      std::move(sampler), std::move(rngs), control.keepTrainingFits});
    // moving the vectors keeps their buffers, so the chains' borrowed
    // pointers stay valid for the holder's lifetime
    owned->ownedResponse = std::move(response);
    owned->ownedBinomialTrials = std::move(trials);
    owned->ownedWeights = std::move(weights);
    owned->ownedOffset = std::move(offset);
    owned->ownedTestOffset = std::move(testOffset);
    if (!owned->ownedTestOffset.empty())
      owned->sampler->setTestOffset(owned->ownedTestOffset.data());

    R_SetExternalPtrAddr(result, owned.release());
    UNPROTECT(2);
    return result;
  });
}

// The counts-capability probe shared by bartcore_setCounts,
// bartcore_setCategoryOffset and bartcore_setCategoryTestOffset. The R5
// methods' own requireCountsCapability refuses first, so this backstops a
// caller that skips the R5 layer.
static void requireCountsMutationCapability(const bartcore::SamplerShape& shape,
                                            const char* caller) {
  if (!shape.supportsCountsMutation)
    Rf_error("%s: requires a multinomial (softmax) sampler", caller);
}

// Replaces a binomial (logistic) sampler's successes and failures, an n x 2
// integer matrix as creation reads it, the trials their row sums. Nothing is
// drawn: the engine rebuilds its working response from the latents in force
// and the next sweep draws them under the new trials first. Validation is
// total before anything is installed, and the new values are copied into the
// buffers the engine already borrows.
static SEXP setBinomialCounts(BartcoreHolder& holder,
                              const bartcore::SamplerShape& shape,
                              SEXP countsExpr) {
  size_t n = shape.numObservations;
  return unwindProtect([&, successes = std::vector<double>{},
                        trials = std::vector<double>{}]() mutable -> SEXP {
    // dims is an attribute of the rooted countsExpr; the PROTECT is what the
    // PROTECT-balance analyzer reads
    SEXP dimsExpr = PROTECT(Rf_getAttrib(countsExpr, R_DimSymbol));
    if (!Rf_isInteger(countsExpr) || Rf_xlength(dimsExpr) != 2 ||
        static_cast<size_t>(INTEGER(dimsExpr)[0]) != n ||
        INTEGER(dimsExpr)[1] != 2)
      Rf_error("$setResponse: requires an integer matrix of %lu observations x "
               "2, the successes and failures",
               static_cast<unsigned long>(n));
    UNPROTECT(1);
    readBinomialCounts(INTEGER(countsExpr), n, successes, trials,
                       "$setResponse");
    bartcore_bridge::refuseWeightedTrialsOverCap(
      "$setResponse", holder.sampler->weights(), trials.data(), n);
    const double* y = adoptVector(holder.ownedResponse, successes.data(), n);
    const double* t = adoptVector(holder.ownedBinomialTrials, trials.data(), n);
    holder.sampler->setBinomialCounts(y, t);
    return R_NilValue;
  });
}

// Replaces a multinomial (softmax) sampler's response: the n x K
// category-major count matrix and the trials n_i = sum_k y_ik it implies, a
// zero row sum accepted as at creation. The trees carry over, fitted to the
// previous counts. R's $setResponse reaches it with a count matrix, a binomial
// sampler's successes and failures included; the flat response conduit
// cannot serve, since the combiner names the chain's y out and reads these
// counts directly.
//
// K is fixed, being the forest count, and so is n: every combiner buffer and
// every forest allocation is sized by it, and only $setData moves it. A shape
// mismatch is refused naming both (parseMultinomialCounts).
//
// COST: the sweep draws n_i Polya-Gamma variates per observation per category
// (combiner.hpp drawForestGlue sums n_i PG(1, psi)), so a swap to large row
// sums multiplies sweep cost by mean(n_i) - a data property, not a defect, but
// one a caller replacing single-trial labels with grouped counts should know.
//
// Validation is total before anything is installed: the combiner BORROWS
// ownedCounts.data(), so an in-place write would BE the mutation and an error
// midway would leave half-new counts. The scratch is built and checked whole,
// then swapped in, then the engine is pointed at the fresh buffers. The
// scratch rides the unwindProtect closure, so an error frees it.
SEXP bartcore_setCounts(SEXP ptrExpr, SEXP countsExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  if (shape.holdsTrials) return setBinomialCounts(holder, shape, countsExpr);
  // The capability probe comes FIRST, and it is not a forest count: BCF also
  // carries several forests and owns no counts, while a future coupling that
  // did would have to opt in here.
  requireCountsMutationCapability(shape, "$setResponse");
  size_t n = shape.numObservations;
  // K for a counts-owning coupling; the reported-location count IS the category
  // count, so there is no second field to keep in step with it
  size_t K = shape.numReportedLocations;

  return unwindProtect([&, counts = std::vector<int>{},
                        trials = std::vector<int>{}]() mutable -> SEXP {
    bartcore_bridge::parseMultinomialCounts(countsExpr, n, K, counts, trials,
                                            "$setResponse");
    bartcore_bridge::refuseMultinomialWeightsOverCap(
      holder.sampler->weights(), n, trials.data(), "$setResponse");

    holder.ownedCounts.swap(counts);
    holder.ownedTrials.swap(trials);
    holder.sampler->setCounts(holder.ownedCounts.data(),
                              holder.ownedTrials.data());
    return R_NilValue;
  });
}

// Installs (or clears, at NULL) a multinomial sampler's n x K category offset:
// the latent becomes f_ik + o_ik, so the offset enters the margins, the working
// responses and the reported softmax, and never a leaf value. It is the
// response-side counterpart of bartcore_setCounts, and NOT bartcore_setOffset,
// whose vector the response model adds to every reported channel after the
// forests are blended - past the softmax, where a shift means nothing a
// modeler wants (a common per-observation shift is the softmax's own null
// direction, which is why the flat entry stays refused here).
//
// n and K are fixed, as they are for the counts; a length that happens to match
// from a transposed matrix is refused on dimensions. Validation is total before
// anything is installed, for the reason the counts entrance states: the
// combiner BORROWS ownedCategoryOffset.data(), so an in-place write would BE
// the mutation. Clearing returns the sampler to the exact offset-free path,
// pointer for pointer.
//
// This one shifts the TRAIN latent only. The test rows are other rows, so they
// carry their own offset (bartcore_setCategoryTestOffset), and predict takes
// its own per call; neither is derived from this one.
SEXP bartcore_setCategoryOffset(SEXP ptrExpr, SEXP offsetExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  // the capability probe comes FIRST and is not a forest count, exactly as the
  // counts entrance's is: the coupling that owns an n x K count response is the
  // one with an n x K linear predictor to shift
  requireCountsMutationCapability(shape, "$setCategoryOffset");
  size_t n = shape.numObservations;
  size_t K = shape.numReportedLocations;

  return unwindProtect([&, offset = std::vector<double>{}]() mutable -> SEXP {
    parseCategoryOffset(offsetExpr, n, K, offset, "$setCategoryOffset");
    holder.ownedCategoryOffset.swap(offset);
    const double* installed = holder.ownedCategoryOffset.empty()
      ? NULL : holder.ownedCategoryOffset.data();
    holder.sampler->setCategoryOffset(installed);
    return R_NilValue;
  });
}

// Installs (or clears, at NULL) a multinomial sampler's nTest x K category test
// offset: the reported test channel becomes softmax(f_test + o_test), formed
// where the train blend forms softmax(f + o). Nothing else moves - the test
// fits enter no likelihood - so a run under this offset alone is bitwise a run
// without one on every train channel.
//
// The shape is pinned to the CURRENT test rows, which is also why installing
// test predictors is refused while one is here: the offset describes the rows
// being replaced, and no row-count coincidence makes it describe the new ones.
// Clearing first is the explicit way through. Validation is total before
// anything is installed, as at every borrowed-buffer entrance.
SEXP bartcore_setCategoryTestOffset(SEXP ptrExpr, SEXP offsetExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  // the capability probe comes FIRST and is not a forest count: what makes a
  // per-category test shift meaningful is the softmax test blend, which arrived
  // with the count response
  requireCountsMutationCapability(shape, "$setCategoryTestOffset");
  size_t nTest = shape.numTestObservations;
  size_t K = shape.numReportedLocations;

  return unwindProtect([&, offset = std::vector<double>{}]() mutable -> SEXP {
    parseCategoryTestOffset(offsetExpr, nTest, K, offset,
                            "$setCategoryTestOffset");
    holder.ownedCategoryTestOffset.swap(offset);
    const double* installed = holder.ownedCategoryTestOffset.empty()
      ? NULL : holder.ownedCategoryTestOffset.data();
    holder.sampler->setCategoryTestOffset(installed);
    return R_NilValue;
  });
}

// Forest addressing on the entry points that name one: 0-based and
// unconverted, so the bound is the sampler's own forest count.
static size_t forestIndexFrom(SEXP forestExpr,
                              const bartcore::SamplerShape& shape) {
  size_t forestIndex = static_cast<size_t>(Rf_asInteger(forestExpr));
  if (forestIndex >= shape.numForests) Rf_error("forest index out of range");
  return forestIndex;
}

// Whether a keep, of the response's scale, of a leaf covariate's center and
// scale or of a numeric basis's scale, is to be warned of NOW: on this
// holder's first keep of any kind, through whichever setter, and never again.
static bool firstKeep(BartcoreHolder& holder, bool kept) {
  bool first = kept && !holder.scaleKeptWarned;
  if (first) holder.scaleKeptWarned = true;
  return first;
}

// Installs a forest's basis. At updateBasisScaleExpr FALSE the swap moves no
// prior and returns NULL. At TRUE the engine also takes a numeric forest's
// default scale again from the column, over the rows in the likelihood
// (Sampler::setForestBasisRescaled), and the answer is an integer: 1 where the
// scale in force was kept because fewer than two rows are in, 2 where it was
// kept because the column has no scale over them, 3 where it was kept because
// their frequency counts total at most 1, each on the holder's first
// keep of any kind only (firstKeep), and 0 otherwise. R names the refusals it
// can reach before the call; the engine's own refusal is the generic one.
SEXP bartcore_setForestBasis(SEXP ptrExpr, SEXP forestExpr, SEXP basisExpr,
                             SEXP updateBasisScaleExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bool updateBasisScale = Rf_asLogical(updateBasisScaleExpr) == TRUE;
  bartcore::SamplerShape shape = holder.sampler->shape();
  size_t n = shape.numObservations;
  // A capability probe, not a forest count: a basis is defined only as what the
  // amplitudes multiply, and a K-forest multinomial (K >= 2) defeats a
  // numForests test. totalAmplitudes is 0 off a combiner and 0 for the
  // multinomial combiner, so the single-forest case this already covered keeps
  // its refusal.
  if (holder.sampler->totalAmplitudes() == 0)
    Rf_error("a forest basis requires a sampler whose forests carry "
             "amplitudes");
  size_t forestIndex = forestIndexFrom(forestExpr, shape);
  if (!Rf_isReal(basisExpr) || Rf_xlength(basisExpr) == 0 || n == 0 ||
      Rf_xlength(basisExpr) % static_cast<R_xlen_t>(n) != 0)
    Rf_error("basis length must be a multiple of the number of observations");
  size_t numColumns = static_cast<size_t>(Rf_xlength(basisExpr)) / n;
  return unwindProtect([&, rowMajor = std::vector<double>{}]() mutable -> SEXP {
    // R holds a matrix COLUMN-major and the engine reads a basis ROW-major (the
    // contraction with the forest's amplitude vector is its only read), so the
    // transposition happens here, once, on the way in
    rowMajor.resize(n * numColumns);
    const double* values = REAL(basisExpr);
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < numColumns; ++j) {
        double value = values[j * n + i];
        if (!R_FINITE(value)) Rf_error("a forest basis value is not finite");
        rowMajor[i * numColumns + j] = value;
      }
    if (!updateBasisScale) {
      if (!holder.sampler->setForestBasis(forestIndex, rowMajor.data(),
                                          numColumns))
        Rf_error("the sampler refuses this basis for the forest");
      return R_NilValue;
    }
    bartcore::BasisRescaleResult result =
      holder.sampler->setForestBasisRescaled(forestIndex, rowMajor.data(),
                                             numColumns);
    int answer = 0;
    switch (result) {
    case bartcore::BasisRescaleResult::refused:
      Rf_error("the sampler refuses this basis for the forest");
    case bartcore::BasisRescaleResult::rescaled:
      break;
    case bartcore::BasisRescaleResult::keptTooFewRows:
      answer = firstKeep(holder, true) ? 1 : 0;
      break;
    case bartcore::BasisRescaleResult::keptConstant:
      answer = firstKeep(holder, true) ? 2 : 0;
      break;
    case bartcore::BasisRescaleResult::keptTotalAtMostOne:
      answer = firstKeep(holder, true) ? 3 : 0;
      break;
    }
    return Rf_ScalarInteger(answer);
  });
}

// A caller-supplied per-forest, per-observation weight: a multiplicative
// precision factor on that forest's own leaf conditionals, composing with the
// case weights (bartcore/chain.hpp states the semantics and its two edges).
SEXP bartcore_setForestWeights(SEXP ptrExpr, SEXP forestExpr,
                               SEXP weightsExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  // The capability probe comes FIRST, and it is not a forest count: a K-forest
  // multinomial carries several forests and admits no such weight.
  if (!shape.supportsForestWeights) {
    // This is the only per-forest, per-observation channel a caller can reach,
    // so it is where an attempt to restrict a softmax sampler's rows to one
    // category arrives - and that is refused on model grounds rather than for
    // want of an implementation, permanently. A multinomial mask is GLOBAL
    // ($setActiveRows); the coupling's own setActiveRows carries the argument.
    if (shape.supportsCountsMutation)
      Rf_error("a multinomial mask applies to every category: the softmax "
               "margin reads all K forests, so a row cannot leave one "
               "category's likelihood alone");
    Rf_error("$setForestWeights: requires a sampler that carries "
             "forest amplitudes");
  }
  size_t forestIndex = forestIndexFrom(forestExpr, shape);
  size_t n = shape.numObservations;
  if (!Rf_isReal(weightsExpr) ||
      static_cast<size_t>(Rf_xlength(weightsExpr)) != n)
    Rf_error("forest weight length must match the number of observations");
  // defense in depth: dbartsSampler$setForestWeights already
  // enforces this; load-bearing only for a direct .Call
  // bypassing it
  const double* weights = REAL(weightsExpr);
  for (size_t i = 0; i < n; ++i)
    if (!R_FINITE(weights[i]) || weights[i] < 0.0)
      Rf_error("forest weights must be finite and non-negative");
  // Copy rather than retain: PROT_COUNT is a fixed enum, so a per-forest
  // multiplicity cannot take a protection slot. Growing the outer vector never
  // relocates an inner vector's storage, so an installed pointer survives.
  holder.ownedForestWeights.resize(shape.numForests);
  std::vector<double>& owned = holder.ownedForestWeights[forestIndex];
  owned.assign(weights, weights + n);
  holder.sampler->setForestWeights(forestIndex, owned.data());
  return R_NilValue;
}

// What the setters that can re-derive the response transform return to R:
// firstKeep's answer, as a logical.
static SEXP firstScaleKept(BartcoreHolder& holder,
                           bartcore::ResponseUpdateResult result) {
  return Rf_ScalarLogical(
    firstKeep(holder,
              result == bartcore::ResponseUpdateResult::scaleKept)
      ? TRUE
      : FALSE);
}

// An answer carrying the leaf covariates a re-derivation kept: \p value, a
// vector of its own (Rf_ScalarLogical answers R's shared TRUE and FALSE,
// which must never carry an attribute), and "standardization.kept", the kept
// covariates' positions from 1, for R to read and strip. R_NilValue where
// none was kept.
static SEXP keptCovariatesAnswer(bool value,
                                 const std::vector<std::uint8_t>& kept) {
  R_xlen_t numKept = 0;
  for (std::uint8_t flag : kept) numKept += flag != 0 ? 1 : 0;
  if (numKept == 0) return R_NilValue;
  SEXP resultExpr = PROTECT(Rf_allocVector(LGLSXP, 1));
  LOGICAL(resultExpr)[0] = value ? TRUE : FALSE;
  SEXP keptExpr = Rf_allocVector(INTSXP, numKept);
  setAttribByName(resultExpr, "standardization.kept", keptExpr);
  for (size_t j = 0, k = 0; j < kept.size(); ++j)
    if (kept[j] != 0) INTEGER(keptExpr)[k++] = static_cast<int>(j + 1);
  UNPROTECT(1);
  return resultExpr;
}

// A re-derivation of the leaf covariate standardization at \p caller, which
// a gp sampler holding saved draws refuses before anything moves, a saved gp
// draw replaying only under the standardization it was drawn with.
static void refuseSavedGPStandardizationUpdate(
    const bartcore::SamplerBase& sampler, const char* caller,
    bool updateStandardization) {
  if (!updateStandardization ||
      !bartcore_bridge::holdsSavedGPDraws(sampler.shape()))
    return;
  Rf_error("%s: 'updateStandardization' cannot be TRUE for a sampler with gp "
           "leaves that holds saved draws: a saved gp draw replays only "
           "under the covariate standardization it was drawn with; derive it "
           "during burn-in, before draws are saved, or make a new sampler",
           caller);
}

// The two setters of rows refuse a re-derivation before they install
// anything, so a refused call leaves the weights and the mask as they were:
// of the transform on a sampler of several forests, whose conduit the caller
// names, or whose chains hold offsets their sweep hook wrote, and of either
// on gp leaves holding saved draws. Several forests take
// no leaf covariate, so their standardization has nothing to derive.
static void refuseRowsRederivation(const bartcore::SamplerBase& sampler,
                                   const char* caller, ResponseConduit conduit,
                                   int updateScale,
                                   bool updateStandardization) {
  refuseMultiForestResponseMutation(sampler, caller, conduit, updateScale);
  refuseSavedGPDrawReanchor(sampler, caller, updateScale);
  refuseChainOffsetRederivation(sampler, caller, updateScale);
  refuseSavedGPStandardizationUpdate(sampler, caller, updateStandardization);
}

// Sampler::rederiveStandardization for \p caller. The sampler tests each
// covariate as its leaves' own derivation does, so nothing past an allocation
// throws; a throw can leave the chains on different standardizations, so the
// sampler is released and re-created from its stored state on its next use,
// as a setData that fails part-way is. Raises outside the handler, and owns
// nothing across the raise.
static std::vector<std::uint8_t> rederiveOrRelease(BartcoreHolder& holder,
                                                   const char* caller,
                                                   const std::uint8_t* replaced,
                                                   bool tooFewUnitsIn) {
  char failure[256] = "";
  try {
    return holder.sampler->rederiveStandardization(replaced, tooFewUnitsIn);
  } catch (const std::exception& error) {
    std::snprintf(failure, sizeof(failure), "%s", error.what());
  } catch (...) {
    std::snprintf(failure, sizeof(failure), "unknown C++ exception");
  }
  holder.sampler.reset();
  Rf_error("%s failed part-way (%s), so the sampler was released; its next "
           "use re-creates it from its stored state, as after a reload",
           caller, failure);
}

// And once the rows are installed: at updateScale true the transform, and
// then at updateStandardization every leaf covariate's standardization,
// re-derived over the rows now in, with no engine call for either otherwise.
// A transform kept for want of two response values in keeps the prior in
// force, so every covariate keeps with it, whatever its spread there; so
// does every covariate where \p tooFewUnitsIn says the host counted fewer
// than two of its units in (a hazard fit's subjects).
// The answer is firstKeep's for a keep of either, carrying, where a leaf
// covariate was kept, keptCovariatesAnswer's positions and "scale.kept",
// whether the transform was kept with them.
static SEXP rederiveAfterInstall(BartcoreHolder& holder, const char* caller,
                                 int updateScale, bool updateStandardization,
                                 bool tooFewUnitsIn) {
  bool scaleKept = updateScale == TRUE &&
                   holder.sampler->rederiveScale() ==
                     bartcore::ResponseUpdateResult::scaleKept;
  std::vector<std::uint8_t> kept;
  if (updateStandardization && scaleKept)
    kept.assign(holder.sampler->shape().numLeafCovariates, 1);
  else if (updateStandardization)
    kept = rederiveOrRelease(holder, caller, nullptr, tooFewUnitsIn);
  SEXP resultExpr = keptCovariatesAnswer(false, kept);
  if (resultExpr == R_NilValue)
    return Rf_ScalarLogical(firstKeep(holder, scaleKept) ? TRUE : FALSE);
  PROTECT(resultExpr);
  LOGICAL(resultExpr)[0] = firstKeep(holder, true) ? TRUE : FALSE;
  setAttribByName(resultExpr, "scale.kept",
                  Rf_ScalarLogical(scaleKept ? TRUE : FALSE));
  UNPROTECT(1);
  return resultExpr;
}

// A per-observation 0/1 mask saying which rows are in the data set this sweep:
// an inactive row leaves every sufficient statistic, every family-level
// parameter update and its own latent draw, while keeping its leaf occupancy
// and its fitted value (bartcore/chain.hpp states the semantics). The
// capability probe comes FIRST and never switches on the family - Student-t
// reports as gaussian - then the length; the exact-{0,1} scan and the all-ones
// normalization are the engine's, so every surface inherits them. NULL clears.
// The values are copied into the sampler, so nothing is retained here.
// updateScale re-derives the response transform, and updateStandardization
// the leaf covariate standardization, over the rows the mask leaves in, after
// the install; every refusal comes before it. tooFewUnitsExpr, TRUE or NULL,
// is the host's count of its units in after the call, fewer than two. The
// answer is rederiveAfterInstall's.
SEXP bartcore_setActiveRows(SEXP ptrExpr, SEXP activeExpr,
                            SEXP updateScaleExpr,
                            SEXP updateStandardizationExpr,
                            SEXP tooFewUnitsExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  int updateScale = Rf_asLogical(updateScaleExpr);
  bool updateStandardization = Rf_asLogical(updateStandardizationExpr) == TRUE;
  bool tooFewUnits =
    !Rf_isNull(tooFewUnitsExpr) && Rf_asLogical(tooFewUnitsExpr) == TRUE;
  // Every shipped family implements the channel, multinomial included (there
  // the mask is GLOBAL: it lands on the softmax coupling's K interleaved
  // precisions, since the response holds none of its own). The probe stays as
  // the contract's first step - a family that does not override the base
  // refusal is refused here rather than silently ignored, which is the
  // r-c-division defect this channel's shape exists to avoid.
  if (!shape.supportsActiveRows)
    Rf_error("active-row masking is not implemented for this response family");
  refuseRowsRederivation(*holder.sampler, "$setActiveRows",
                         ResponseConduit::activeRows, updateScale,
                         updateStandardization);
  if (activeExpr == R_NilValue) {
    holder.sampler->setActiveRows(NULL);
    return rederiveAfterInstall(holder, "$setActiveRows", updateScale,
                                updateStandardization, tooFewUnits);
  }
  size_t n = shape.numObservations;
  if (!Rf_isReal(activeExpr) ||
      static_cast<size_t>(Rf_xlength(activeExpr)) != n)
    Rf_error("active row length must match the number of observations");
  // the value refusal, stated once for both surfaces; with the capability
  // and the re-derivation probed above, no other reason to refuse remains
  refuseNonBinaryMask(REAL(activeExpr), n);
  holder.sampler->setActiveRows(REAL(activeExpr));
  return rederiveAfterInstall(holder, "$setActiveRows", updateScale,
                              updateStandardization, tooFewUnits);
}

// The sampler's forest count, the R twin of dbarts_sampler_numForests. The R5
// readers stack their per-forest reads at forest = NULL and need the bound; a
// capability probe cannot supply it, since a plain single-forest sampler
// answers no to every one of them.
SEXP bartcore_numForests(SEXP ptrExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  return Rf_ScalarInteger(
    static_cast<int>(holder.sampler->shape().numForests));
}

// Each column's level count as the store recorded it at creation, 0 for a
// column not split by subset: what a warm start reads for a donor's factor
// column of codes, whose labels R does not hold.
SEXP bartcore_categoryCounts(SEXP ptrExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  const bartcore::ColumnStore& store(holder.sampler->data());
  SEXP result =
    PROTECT(Rf_allocVector(INTSXP, static_cast<R_xlen_t>(store.numPredictors)));
  for (size_t j = 0; j < store.numPredictors; ++j)
    INTEGER(result)[j] = store.splitsBySubset(j)
      ? static_cast<int>(store.categoryCounts[j]) : 0;
  UNPROTECT(1);
  return result;
}

// The engine's own test row count, which the R object's x.test slot mirrors.
// An install that fails part way leaves the engine with none while a refusal
// leaves the previous rows in place, so R's error path reads this to tell
// which one it met.
SEXP bartcore_numTestObservations(SEXP ptrExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  return Rf_ScalarReal(
    static_cast<double>(holder.sampler->shape().numTestObservations));
}

// One forest's own tree count. getTrees' R5 method needs this to default and
// validate treeNums PER FOREST: forest 1's count (control@n.trees) need not
// match a later forest's own declared n.trees (a forest() term or a forests =
// entry may set one), so a single shared bound is wrong for either purpose.
SEXP bartcore_numTreesInForest(SEXP ptrExpr, SEXP forestExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  size_t forestIndex = forestIndexFrom(forestExpr, shape);
  return Rf_ScalarInteger(
    static_cast<int>(holder.sampler->numTreesInForest(forestIndex)));
}

// One forest's amplitudes, its own q_f x numChains matrix, or - at a NULL
// forest - the whole vector stacked forest-major, sum_f q_f x numChains, which
// is the shape the run's own glue channel carries. The vector is RAGGED, forest
// f being as wide as its basis, so a caller wanting one block names it.
SEXP bartcore_getForestAmplitudes(SEXP ptrExpr, SEXP forestExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  size_t total = holder.sampler->totalAmplitudes();
  if (total == 0)
    Rf_error("forest amplitudes require a sampler whose forests carry them");
  bool wholeVector = Rf_isNull(forestExpr);
  size_t forestIndex = wholeVector ? 0 : forestIndexFrom(forestExpr, shape);
  size_t offset = 0;
  if (!wholeVector)
    for (size_t f = 0; f < forestIndex; ++f)
      offset += holder.sampler->numForestAmplitudes(f);
  size_t numAmplitudes =
    wholeVector ? total : holder.sampler->numForestAmplitudes(forestIndex);
  size_t numChains = shape.numChains;
  SEXP result = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(numAmplitudes),
                                       static_cast<int>(numChains)));
  std::vector<double> amplitudes(total);
  for (size_t c = 0; c < numChains; ++c) {
    holder.sampler->amplitudes(c, amplitudes.data());
    for (size_t j = 0; j < numAmplitudes; ++j)
      REAL(result)[c * numAmplitudes + j] = amplitudes[offset + j];
  }
  UNPROTECT(1);
  return result;
}

// One forest's internal-scale function values, numObservations x numChains
// (forest 0 prognostic, 1 treatment).
SEXP bartcore_getForestFits(SEXP ptrExpr, SEXP forestExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  size_t forestIndex = forestIndexFrom(forestExpr, shape);
  size_t n = shape.numObservations;
  size_t numChains = shape.numChains;
  SEXP result = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n),
                                       static_cast<int>(numChains)));
  for (size_t c = 0; c < numChains; ++c)
    holder.sampler->forestTotalFits(c, forestIndex, REAL(result) + c * n);
  UNPROTECT(1);
  return result;
}

// The combined per-observation location on the RESPONSE scale and WITHOUT the
// offset, numObservations x numChains - what the recorded training channel
// carries with the offset folded in, which is the read a host driving an outer
// block one sweep at a time needs offset-free. The shape refusal is the
// ENGINE'S, mapped here to a named error: a second test on this side would
// make Chain::fitsWithoutOffset's own branch unreachable from R and from
// tests/cpp alike, which is untested dead code.
SEXP bartcore_getFitsWithoutOffset(SEXP ptrExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  size_t n = shape.numObservations;
  size_t numChains = shape.numChains;
  SEXP result = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n),
                                       static_cast<int>(numChains)));
  for (size_t c = 0; c < numChains; ++c) {
    if (!holder.sampler->fitsWithoutOffset(c, REAL(result) + c * n)) {
      UNPROTECT(1);
      Rf_error("getFitsWithoutOffset: a multi-location sampler (multinomial) "
               "reports one softmax probability channel per category and not a "
               "single additive location, so it has no offset-free fit; use "
               "predict(x) for the current state's probabilities, which "
               "reports the saved samples instead when keepTrees is TRUE");
    }
  }
  UNPROTECT(1);
  return result;
}

// The current heteroscedastic variance surface s^2(x) on the ORIGINAL response
// scale, numObservations (or numTestObservations) x numChains - the mid-sweep
// read of the run's own variance and varianceTest channels. Null where those
// channels report nothing: off a variance forest, and at a test read with no
// test rows. Both conditions are read off the engine's own shape, which is what
// sizes the matrix anyway, so they are the same predicates
// Chain::currentVarianceFits refuses on; its bool is redundant here and dropped.
SEXP bartcore_getVariance(SEXP ptrExpr, SEXP testExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  bool test = Rf_asLogical(testExpr) == TRUE;
  if (!shape.hasVarianceForest) return R_NilValue;
  size_t n = test ? shape.numTestObservations : shape.numObservations;
  if (test && n == 0) return R_NilValue;
  size_t numChains = shape.numChains;
  SEXP result = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n),
                                       static_cast<int>(numChains)));
  for (size_t c = 0; c < numChains; ++c)
    holder.sampler->currentVarianceFits(c, test, REAL(result) + c * n);
  UNPROTECT(1);
  return result;
}

static const char* leafModelName(bartcore::LeafModelKind kind) {
  switch (kind) {
  case bartcore::LeafModelKind::monotone: return "monotone";
  case bartcore::LeafModelKind::linear: return "linear";
  case bartcore::LeafModelKind::gp: return "gp";
  case bartcore::LeafModelKind::constant: break;
  }
  return "constant";
}

// One forest's leaf-prior calibration in RESPONSE units, one ROW per chain:
// the chains carry their own transforms and their own drawn k. The R reader
// takes k per chain and reports each other quantity once, NA where the chains
// disagree. The leaf-model tag rides as an attribute because it is a property
// of the sampler, not of a chain. map.anchor and map.unit are internal: R
// records both at creation and reports neither. named.sd is the sd the forest
// states, NaN where it states none, and map.sd a map forest's sd in force,
// both response units. multiplier is what a map forest multiplies, 0 for
// nothing, 1 for levels and 2 for numbers, and amplitude.held 1 where its
// coefficient is held; both NaN off the map. basis.scale is the scale a
// numeric forest holds, NaN where it holds none, and basis.scale.all.rows 1
// where it was read from every row because too few were in the likelihood.
// amplitude.df is the df a drawn forest states of its coefficient, +Inf for a
// normal one, NaN where none is stated.
// share is a forest's part of the prior total it shares with the other
// forests with no basis that state no sd, NaN on every other forest; such a
// forest's k is the group's and its named.sd the group's.
SEXP bartcore_getLeafPrior(SEXP ptrExpr, SEXP forestExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  size_t forestIndex = forestIndexFrom(forestExpr, shape);
  // the seven every forest reports, then the calibration map's: NaN on a
  // forest with no map entry, and the two amplitude columns exclusive per
  // forest on one that has
  const char* const columnNames[] = {
    "prior.scale", "prior.sd", "prior.mean", "k",
    "k.has.hyperprior", "response.scale", "response.shift",
    "amplitude.prior.variance", "amplitude.prior.scale", "basis.scale",
    "map.anchor", "k.prior.scale", "named.sd", "map.unit", "map.sd",
    "multiplier", "amplitude.held", "basis.scale.all.rows", "amplitude.df",
    "share"
  };
  size_t numColumns = sizeof columnNames / sizeof columnNames[0];
  size_t numChains = shape.numChains;
  SEXP resultExpr = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(numChains),
                                           static_cast<int>(numColumns)));
  double* result = REAL(resultExpr);
  for (size_t c = 0; c < numChains; ++c) {
    bartcore::ForestCalibration calibration =
      holder.sampler->forestCalibration(c, forestIndex);
    result[c] = calibration.priorScale;
    result[c + numChains] = calibration.priorSd;
    result[c + 2 * numChains] = calibration.priorMean;
    result[c + 3 * numChains] = calibration.k;
    result[c + 4 * numChains] = calibration.kHasHyperprior ? 1.0 : 0.0;
    result[c + 5 * numChains] = calibration.responseScale;
    result[c + 6 * numChains] = calibration.responseShift;
    result[c + 7 * numChains] = calibration.amplitudePriorVariance;
    result[c + 8 * numChains] = calibration.amplitudePriorScale;
    result[c + 9 * numChains] = calibration.basisScale;
    result[c + 10 * numChains] = calibration.mapAnchor;
    result[c + 11 * numChains] = calibration.kPriorScale;
    result[c + 12 * numChains] = calibration.namedSd;
    result[c + 13 * numChains] = calibration.mapUnit;
    result[c + 14 * numChains] = calibration.mapSd;
    bool mapped = !std::isnan(calibration.mapAnchor);
    double notMapped = std::numeric_limits<double>::quiet_NaN();
    result[c + 15 * numChains] =
      mapped ? static_cast<double>(calibration.kind) : notMapped;
    result[c + 16 * numChains] =
      mapped ? (calibration.amplitudeHeld ? 1.0 : 0.0) : notMapped;
    result[c + 17 * numChains] =
      mapped ? (calibration.basisScaleFromAllRows ? 1.0 : 0.0) : notMapped;
    result[c + 18 * numChains] = calibration.amplitudeDf;
    result[c + 19 * numChains] = calibration.share;
  }
  SEXP dimNamesExpr = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(dimNamesExpr, 0, R_NilValue);
  SEXP columnNamesExpr =
    PROTECT(Rf_allocVector(STRSXP, static_cast<R_xlen_t>(numColumns)));
  for (size_t j = 0; j < numColumns; ++j)
    SET_STRING_ELT(columnNamesExpr, static_cast<R_xlen_t>(j),
                   Rf_mkChar(columnNames[j]));
  SET_VECTOR_ELT(dimNamesExpr, 1, columnNamesExpr);
  Rf_setAttrib(resultExpr, R_DimNamesSymbol, dimNamesExpr);
  setAttribByName(resultExpr, "leaf.model",
                  Rf_mkString(leafModelName(shape.leafModel)));
  UNPROTECT(3);
  return resultExpr;
}

// Names one forest's leaf-prior sd on every chain, response units: a fixed k
// becomes the data's scale over it, a drawn k's chi prior takes that scale,
// and the engine restates both whenever the response transform moves. Two
// error channels: a CAPABILITY answer (no such forest, or a combiner owns the
// calibration) and a MALFORMED VALUE. Neither the response transform, a drawn
// k, sigma nor the tree prior moves, and a write of the sd the forest holds
// is skipped inside the engine, so a write-back cannot perturb a draw.
SEXP bartcore_setLeafPrior(SEXP ptrExpr, SEXP forestExpr, SEXP namedSdExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  size_t forestIndex = forestIndexFrom(forestExpr, shape);
  double namedSd = Rf_asReal(namedSdExpr);
  if (!std::isfinite(namedSd) || namedSd <= 0.0)
    Rf_error("the leaf prior's sd must be a positive finite number");
  // $setLeafPrior routes every combiner-carrying sampler to the two entries
  // below first, so this generic message only backstops a caller that skips
  // the R5 layer.
  if (!holder.sampler->setForestNamedSd(forestIndex, namedSd))
    Rf_error("this forest's leaf scale comes from a multi-forest "
             "calibration map, which owns both halves of its calibration; "
             "a multinomial sampler restates its k as normal(k = ), and an "
             "amplitude sampler a forest's spread as forests = "
             "list(forest(sd = ), ...)");
  return R_NilValue;
}

// Restates every forest's fixed k, leaving the leaf scales: the multinomial
// category forests' only writable spread. k is any positive value, Inf
// included. The refusal predicate is the same on every forest of such a
// sampler, so a refusal at the first comes before any write.
SEXP bartcore_setForestK(SEXP ptrExpr, SEXP kExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  if (!Rf_isReal(kExpr) || Rf_xlength(kExpr) != 1)
    Rf_error("k must be a single number");
  double k = REAL(kExpr)[0];
  if (ISNAN(k) || k <= 0.0) Rf_error("k must be positive");
  // the capability, not the engine's per-forest predicate, which a
  // single-forest sampler at a fixed k also meets: its k belongs to its model
  if (!shape.supportsCountsMutation)
    Rf_error("a fixed k is restated this way only on the category forests of "
             "a multinomial sampler");
  for (size_t f = 0; f < shape.numForests; ++f)
    if (!holder.sampler->setForestFixedK(f, k))
      Rf_error("a fixed k is restated this way only on the category forests "
               "of a multinomial sampler");
  return R_NilValue;
}

// States one calibration-map forest's sd, in the response's units, as
// forest(sd = ) does at creation. The number is handed on as written: the
// engine divides it by the unit.
SEXP bartcore_setForestSd(SEXP ptrExpr, SEXP forestExpr, SEXP sdExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  size_t forestIndex = forestIndexFrom(forestExpr, shape);
  double sd = Rf_asReal(sdExpr);
  if (!std::isfinite(sd) || sd <= 0.0)
    Rf_error("a forest's sd must be a positive finite number");
  // a map forest whose unit is not positive and finite takes no sd; off the
  // map both are NaN and the engine's refusal below answers
  bartcore::ForestCalibration calibration =
    holder.sampler->forestCalibration(0, forestIndex);
  if (!std::isnan(calibration.mapAnchor) &&
      (!(calibration.mapUnit > 0.0) || !std::isfinite(calibration.mapUnit)))
    Rf_error("%s", bartcore_bridge::forestSdUnitMessage);
  if (!holder.sampler->setForestMapSd(forestIndex, sd))
    Rf_error("a forest's sd is restated only on a sampler whose forests "
             "carry amplitudes");
  return R_NilValue;
}

// States one calibration-map forest's coefficient, as forest(amplitude = )
// does at creation: held TRUE holds it, otherwise df is what it is drawn from,
// the record's amplitude.df (NA none, Inf the normal on a forest with no
// basis); sd, in the response's units, is stated with it where not NA, in the
// same engine call, so every chain is checked for both before either is
// written. What is refused is R's to decide; the engine's false backstops it.
SEXP bartcore_setForestCoefficient(SEXP ptrExpr, SEXP forestExpr,
                                   SEXP heldExpr, SEXP dfExpr, SEXP sdExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  size_t forestIndex = forestIndexFrom(forestExpr, shape);
  if (!Rf_isLogical(heldExpr) || Rf_xlength(heldExpr) != 1 ||
      LOGICAL(heldExpr)[0] == NA_LOGICAL)
    Rf_error("whether a coefficient is held must be TRUE or FALSE");
  if (!Rf_isReal(dfExpr) || Rf_xlength(dfExpr) != 1 || !Rf_isReal(sdExpr) ||
      Rf_xlength(sdExpr) != 1)
    Rf_error("a coefficient's df and a forest's sd must each be one number, "
             "or NA");
  bool held = LOGICAL(heldExpr)[0] == TRUE;
  double df = REAL(dfExpr)[0], sd = REAL(sdExpr)[0];
  if (ISNAN(df)) df = std::numeric_limits<double>::quiet_NaN();
  if (ISNAN(sd)) {
    sd = std::numeric_limits<double>::quiet_NaN();
  } else {
    if (!std::isfinite(sd) || sd <= 0.0)
      Rf_error("a forest's sd must be a positive finite number");
    bartcore::ForestCalibration calibration =
      holder.sampler->forestCalibration(0, forestIndex);
    if (!std::isnan(calibration.mapAnchor) &&
        (!(calibration.mapUnit > 0.0) || !std::isfinite(calibration.mapUnit)))
      Rf_error("%s", bartcore_bridge::forestSdUnitMessage);
  }
  if (!holder.sampler->setForestCoefficientPrior(forestIndex, held, df, sd))
    Rf_error("this forest's coefficient cannot be given that prior on this "
             "sampler");
  return R_NilValue;
}

// Installs one forest's tree prior on every chain: forest a 0-based mean
// forest index, or -1 the variance forest. It reads explicit numbers, not
// records, and checks them as creation does before any chain is written, so
// a refusal changes nothing.
SEXP bartcore_setForestTreePrior(SEXP ptrExpr, SEXP forestExpr,
                                 SEXP baseExpr, SEXP powerExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  if (Rf_xlength(forestExpr) != 1) Rf_error("forest index out of range");
  int forest = Rf_asInteger(forestExpr);
  size_t forestIndex;
  if (forest == -1) {
    if (!shape.hasVarianceForest)
      Rf_error("this sampler has no variance forest");
    forestIndex = bartcore::varianceForestIndex;
  } else if (forest < 0 ||
             static_cast<size_t>(forest) >= shape.numForests) {
    Rf_error("forest index out of range");
  } else {
    forestIndex = static_cast<size_t>(forest);
  }
  if (Rf_xlength(baseExpr) != 1 || Rf_xlength(powerExpr) != 1)
    Rf_error("a tree prior's base and power must each be a single number");
  double base = Rf_asReal(baseExpr), power = Rf_asReal(powerExpr);
  const char* which = forest == -1 ? "variance" : "tree prior";
  if (!(base > 0.0 && base < 1.0)) Rf_error("%s base must be in (0, 1)", which);
  if (!(power > 0.0)) Rf_error("%s power must be positive", which);
  // unreachable while the checks above match the engine's
  if (!holder.sampler->setForestTreePrior(forestIndex, base, power))
    Rf_error("the tree prior install was refused");
  return R_NilValue;
}

SEXP bartcore_getForestVariableCounts(SEXP ptrExpr, SEXP forestExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  size_t forestIndex = forestIndexFrom(forestExpr, shape);
  size_t numPredictors = shape.numPredictors;
  size_t numChains = shape.numChains;
  // counts alias R integers: variable-use counts never approach 2^31
  SEXP result = PROTECT(Rf_allocMatrix(INTSXP, static_cast<int>(numPredictors),
                                       static_cast<int>(numChains)));
  for (size_t c = 0; c < numChains; ++c)
    holder.sampler->forestVariableCounts(
      c, forestIndex,
      reinterpret_cast<uint32_t*>(INTEGER(result)) + c * numPredictors);
  UNPROTECT(1);
  return result;
}

} // extern "C"

namespace bartcore_bridge {

std::atomic<int> interruptAfterPolls{0};

// R_CheckUserInterrupt longjmps when an interrupt is pending; running it
// through R_ToplevelExec catches that jump so the sampler can join its worker
// threads before the interrupt is raised (a bare longjmp would strand them).
// R_ToplevelExec returns FALSE when the wrapped call jumped; the check runs
// under R_tryCatch inside it, so an interrupt or an error (a time limit)
// reaches an exiting handler before R's top-level processing of either.
namespace {
// what the last poll's jump was: an interrupt, or an error R raised from the
// same check (a time limit), whose message is kept to be raised as an error
struct PollOutcome {
  bool jumped = false;
  bool isError = false;
  char message[512];
};
PollOutcome lastPoll;
SEXP pollBody(void*) { R_CheckUserInterrupt(); return R_NilValue; }
SEXP pollHandler(SEXP cond, void*) {
  lastPoll.jumped = true;
  lastPoll.isError = !Rf_inherits(cond, "interrupt");
  if (lastPoll.isError) {
    // the fallback stands if the message cannot be had
    std::snprintf(lastPoll.message, sizeof lastPoll.message, "%s",
                  "error raised while polling for an interrupt");
    SEXP call = PROTECT(Rf_lang2(Rf_install("conditionMessage"), cond));
    SEXP msg = PROTECT(Rf_eval(call, R_BaseEnv));
    std::snprintf(lastPoll.message, sizeof lastPoll.message, "%s",
                  CHAR(STRING_ELT(msg, 0)));
    UNPROTECT(2);
  }
  return R_NilValue;
}
void checkInterrupt(void*) {
  SEXP conds = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(conds, 0, Rf_mkChar("interrupt"));
  SET_STRING_ELT(conds, 1, Rf_mkChar("error"));
  R_tryCatch(pollBody, nullptr, conds, pollHandler, nullptr, nullptr, nullptr);
  UNPROTECT(1);
}
} // namespace
bool userInterrupted() {
  int armed = interruptAfterPolls.load();
  if (armed > 0 && interruptAfterPolls.fetch_sub(1) == 1) {
    lastPoll.jumped = true;
    lastPoll.isError = false;
    return true;
  }
  lastPoll.jumped = false;
  lastPoll.isError = false;
  // the exiting handler takes an interrupt or an error before R's top-level
  // processing of either; R_ToplevelExec contains any other jump, among them
  // one out of the handler itself, which leaves what the handler recorded
  if (R_ToplevelExec(checkInterrupt, nullptr) == FALSE) lastPoll.jumped = true;
  return lastPoll.jumped;
}

[[noreturn]] void raiseInterrupt() {
  if (lastPoll.isError) {
    lastPoll.isError = false;
    Rf_error("%s", lastPoll.message);
  }
  SEXP name = PROTECT(Rf_mkString("dbarts"));
  SEXP ns = PROTECT(R_FindNamespace(name));
  SEXP call = PROTECT(Rf_lang1(Rf_install("signalInterrupt")));
  Rf_eval(call, ns);
  Rf_error("sampler run interrupted");
}

std::uint64_t totalCloseCalls(const bartcore::SamplerBase& sampler) {
  std::uint64_t total = 0;
  for (std::size_t c = 0; c < sampler.shape().numChains; ++c)
    total += sampler.latentStepCounts(c).closeCalls;
  return total;
}

void attachCloseCalls(SEXP target, std::uint64_t closeCalls) {
  if (closeCalls == 0) return;
  SEXP closeCallsExpr =
    PROTECT(Rf_ScalarReal(static_cast<double>(closeCalls)));
  Rf_setAttrib(target, Rf_install("close.calls"), closeCallsExpr);
  UNPROTECT(1);
}

void attachSlowCountTally(SEXP target, const bartcore::SamplerBase& sampler) {
  bartcore::SlowCountTally tally = sampler.slowCountTally();
  if (tally.slowCounts == 0) return;
  SEXP tallyExpr = PROTECT(Rf_allocVector(REALSXP, 4));
  REAL(tallyExpr)[0] = static_cast<double>(tally.slowCounts);
  REAL(tallyExpr)[1] = tally.slowestSeconds;
  REAL(tallyExpr)[2] = static_cast<double>(tally.slowestLeaves);
  REAL(tallyExpr)[3] = static_cast<double>(tally.slowestDownSets);
  SEXP tallyNames = PROTECT(Rf_allocVector(STRSXP, 4));
  SET_STRING_ELT(tallyNames, 0, Rf_mkChar("counts"));
  SET_STRING_ELT(tallyNames, 1, Rf_mkChar("slowest.seconds"));
  SET_STRING_ELT(tallyNames, 2, Rf_mkChar("slowest.leaves"));
  SET_STRING_ELT(tallyNames, 3, Rf_mkChar("slowest.down.sets"));
  Rf_setAttrib(tallyExpr, R_NamesSymbol, tallyNames);
  Rf_setAttrib(target, Rf_install("slow.count"), tallyExpr);
  UNPROTECT(2);
}

bool attachKDivergence(SEXP target, BartcoreHolder& holder) {
  bartcore::KDivergenceReport report = holder.sampler->kDivergence();
  if (report.chains.empty() ||
      (holder.kDivergenceWarned &&
       holder.kDivergenceRevision == report.priorRevision))
    return false;
  holder.kDivergenceWarned = true;
  holder.kDivergenceRevision = report.priorRevision;
  SEXP info = PROTECT(Rf_allocVector(VECSXP, 3));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 3));
  Rf_setAttrib(info, R_NamesSymbol, names);
  SET_STRING_ELT(names, 0, Rf_mkChar("chains"));
  SET_STRING_ELT(names, 1, Rf_mkChar("n.chains"));
  SET_STRING_ELT(names, 2, Rf_mkChar("df"));
  SEXP chains = PROTECT(
    Rf_allocVector(INTSXP, static_cast<R_xlen_t>(report.chains.size())));
  SET_VECTOR_ELT(info, 0, chains);
  for (std::size_t i = 0; i < report.chains.size(); ++i)
    INTEGER(chains)[i] = static_cast<int>(report.chains[i] + 1);
  SET_VECTOR_ELT(
    info, 1,
    Rf_ScalarInteger(static_cast<int>(holder.sampler->shape().numChains)));
  SET_VECTOR_ELT(info, 2, Rf_ScalarReal(report.degreesOfFreedom));
  Rf_setAttrib(target, Rf_install("k.diverged"), info);
  UNPROTECT(3);
  return true;
}

namespace {
SEXP nonFiniteSweepInfo(const CapturedError& error) {
  SEXP info = PROTECT(Rf_allocVector(VECSXP, 5));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 5));
  Rf_setAttrib(info, R_NamesSymbol, names);
  const char* const fields[] = {"message", "chain", "sweep", "grow",
                                "quantity"};
  for (int i = 0; i < 5; ++i) SET_STRING_ELT(names, i, Rf_mkChar(fields[i]));
  SET_VECTOR_ELT(info, 0, Rf_mkString(error.message));
  SET_VECTOR_ELT(info, 1,
                 Rf_ScalarInteger(static_cast<int>(error.chainIndex + 1)));
  // a count of sweeps, which no int bounds
  SET_VECTOR_ELT(info, 2, Rf_ScalarReal(static_cast<double>(error.sweep)));
  SET_VECTOR_ELT(info, 3, Rf_ScalarLogical(error.grow ? TRUE : FALSE));
  SET_VECTOR_ELT(info, 4,
                 Rf_mkString(bartcore::nonFiniteQuantityName(error.quantity)));
  UNPROTECT(2);
  return info;
}
} // namespace

SEXP nonFiniteSweepCarrier(const CapturedError& error) {
  SEXP carrier = PROTECT(Rf_allocVector(VECSXP, 0));
  // protected before the symbol is installed, which can allocate
  SEXP info = PROTECT(nonFiniteSweepInfo(error));
  Rf_setAttrib(carrier, Rf_install("nonfinite.sweep"), info);
  UNPROTECT(2);
  return carrier;
}

void raiseNonFiniteSweep(const CapturedError& error) {
  SEXP info = PROTECT(nonFiniteSweepInfo(error));
  SEXP name = PROTECT(Rf_mkString("dbarts"));
  SEXP ns = PROTECT(R_FindNamespace(name));
  SEXP call = PROTECT(Rf_lang2(Rf_install("stopNonFiniteSweep"), info));
  Rf_eval(call, ns);
  // stopNonFiniteSweep does not return
  Rf_error("%s", error.message);
}

} // namespace bartcore_bridge

extern "C" {

using bartcore_bridge::attachKDivergence;
using bartcore_bridge::attachCloseCalls;
using bartcore_bridge::attachSlowCountTally;
using bartcore_bridge::totalCloseCalls;
using bartcore_bridge::nonFiniteSweepCarrier;
static bool bartcore_userInterrupted() {
  return bartcore_bridge::userInterrupted();
}

// Test hook, unexported: sets the process-wide slow-count threshold in
// seconds (NA leaves it), arms a one-shot allocation failure in the next
// order count, and arms the shared interrupt poll to report an interrupt on
// its interruptAfterPolls-th call (NA leaves it, 0 disarms), returning the
// threshold it replaced.
SEXP bartcore_setMonotoneCountHooks(SEXP slowSecondsExpr,
                                    SEXP failNextCountExpr,
                                    SEXP interruptAfterPollsExpr) {
  bartcore::MonotoneCountHooks& hooks = bartcore::monotoneCountHooks();
  double previous = hooks.slowSeconds.load();
  double slowSeconds = Rf_asReal(slowSecondsExpr);
  if (!ISNAN(slowSeconds)) hooks.slowSeconds.store(slowSeconds);
  hooks.failNextCount.store(Rf_asLogical(failNextCountExpr) == TRUE);
  int interruptAfter = Rf_asInteger(interruptAfterPollsExpr);
  if (interruptAfter != NA_INTEGER)
    bartcore_bridge::interruptAfterPolls.store(
      interruptAfter > 0 ? interruptAfter : 0);
  return Rf_ScalarReal(previous);
}

// Test hook, unexported: arms (TRUE) or disarms a one-shot allocation failure
// in the next test-store build, which every test install reaches - the test
// setters, a creation with test rows and a data swap carrying them.
SEXP bartcore_setTestStoreHooks(SEXP failNextBuildExpr) {
  bartcore::testStoreHooks().failNextBuild.store(
    Rf_asLogical(failNextBuildExpr) == TRUE);
  return R_NilValue;
}

// Test hook, unexported: arms the sweep check to report \p quantity, one of
// its names ("fitted values", "sigma", "fitted variances", "leaf values",
// "linear leaves"), at a chain counted from 1 and its sweep, or its grow sweep
// where grow is TRUE, once; NULL disarms. The chain is left as the sweep left
// it.
SEXP bartcore_setSweepCheckHook(SEXP quantityExpr, SEXP chainExpr,
                                SEXP sweepExpr, SEXP growExpr) {
  bartcore::SweepCheckHooks& hooks = bartcore::sweepCheckHooks();
  hooks.armed.store(false);
  if (Rf_isNull(quantityExpr)) return R_NilValue;
  if (!Rf_isString(quantityExpr) || Rf_length(quantityExpr) != 1)
    Rf_error("internal error: the sweep check's test quantity is not a name");
  const char* name = CHAR(STRING_ELT(quantityExpr, 0));
  bartcore::NonFiniteQuantity quantity = bartcore::NonFiniteQuantity::none;
  for (bartcore::NonFiniteQuantity candidate :
       {bartcore::NonFiniteQuantity::fittedValues,
        bartcore::NonFiniteQuantity::sigma,
        bartcore::NonFiniteQuantity::fittedVariances,
        bartcore::NonFiniteQuantity::leafValues,
        bartcore::NonFiniteQuantity::linearLeaves})
    if (std::strcmp(name, bartcore::nonFiniteQuantityName(candidate)) == 0)
      quantity = candidate;
  int chain = Rf_asInteger(chainExpr);
  double sweep = Rf_asReal(sweepExpr);
  if (quantity == bartcore::NonFiniteQuantity::none || chain == NA_INTEGER ||
      chain < 1 || !(sweep >= 1.0))
    Rf_error("internal error: the sweep check's test hook takes a quantity's "
             "name, a chain from 1 and a sweep from 1");
  hooks.quantity.store(static_cast<int>(quantity));
  hooks.chainIndex.store(static_cast<std::size_t>(chain - 1));
  hooks.sweep.store(static_cast<std::size_t>(sweep));
  hooks.grow.store(Rf_asLogical(growExpr) == TRUE);
  hooks.armed.store(true);
  return R_NilValue;
}

// A run's burn-in and sample counts, refused as 0.9-x refused them: a single
// non-negative integer each, not both zero. A negative count cast to size_t
// would wrap the sweep total and record nothing into slots the run then
// reports as drawn.
static void readRunCounts(SEXP numBurnInExpr, SEXP numSamplesExpr,
                          size_t& numBurnIn, size_t& numSamples) {
  numBurnIn = static_cast<size_t>(
    rc_getInt(numBurnInExpr, "number of burn-in steps", RC_LENGTH | RC_EQ,
              rc_asRLength(1), RC_VALUE | RC_GEQ, 0, RC_END));
  numSamples = static_cast<size_t>(
    rc_getInt(numSamplesExpr, "number of samples", RC_LENGTH | RC_EQ,
              rc_asRLength(1), RC_VALUE | RC_GEQ, 0, RC_END));
  if (numBurnIn == 0 && numSamples == 0)
    Rf_error("either number of burn-in or samples must be positive");
}

// A run of the sampler, its draws returned as a named list. callbackExpr, when
// not NULL, is a compiled fit callback checked where it was given
// (bartcore_checkFitCallback), writing numCallbackValues values per kept draw
// into the list's "callback" array, values x draws (x chains), NA where it
// writes nothing. firstCallbackDraw is the index in the fit of the run's first
// kept draw, which the callback and its errors count from. The callback is
// registered for the channels callbackChannels names (fitCallbackChannels),
// and is never called with R in reach, so nothing here protects a raise.
SEXP bartcore_run(SEXP ptrExpr, SEXP numBurnInExpr, SEXP numSamplesExpr,
                  SEXP callbackExpr, SEXP numCallbackValuesExpr,
                  SEXP callbackChannelsExpr, SEXP firstCallbackDrawExpr,
                  SEXP keepFitsExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerBase& sampler(*holder.sampler);
  const std::uint64_t closeCallsBefore = totalCloseCalls(sampler);

  size_t numBurnIn, numSamples;
  readRunCounts(numBurnInExpr, numSamplesExpr, numBurnIn, numSamples);
  bool hasCallback = !Rf_isNull(callbackExpr);
  size_t numCallbackValues = 0, firstCallbackDraw = 0;
  unsigned int callbackChannels = 0;
  if (hasCallback) {
    if (TYPEOF(callbackExpr) != EXTPTRSXP)
      Rf_error("internal error: a run's callback is not an external pointer");
    numCallbackValues = static_cast<size_t>(
      rc_getInt(numCallbackValuesExpr, "n.callback.values", RC_LENGTH | RC_EQ,
                rc_asRLength(1), RC_VALUE | RC_GT, 0, RC_END));
    firstCallbackDraw = static_cast<size_t>(
      rc_getInt(firstCallbackDrawExpr, "first callback draw",
                RC_LENGTH | RC_EQ, rc_asRLength(1), RC_VALUE | RC_GEQ, 0,
                RC_END));
    callbackChannels =
      bartcore_bridge::fitCallbackChannels(callbackChannelsExpr);
  }
  // FALSE keeps no per-observation channel: the run returns no R array for
  // one, and computes only those a callback names. The counts and the scalars
  // are kilobytes and are allocated either way. NA is refused rather than read as TRUE: it
  // decides how much memory the run allocates and which slots come back null,
  // so a caller that does not know what it asked for must be told.
  int keepFitsFlag = Rf_asLogical(keepFitsExpr);
  if (keepFitsFlag == NA_LOGICAL)
    Rf_error("'keepFits' must be TRUE or FALSE");
  bool keepFits = keepFitsFlag != FALSE;

  bartcore::SamplerShape shape = sampler.shape();
  size_t numObservations = shape.numObservations;
  size_t numPredictors = shape.numPredictors;
  size_t numTestObservations = shape.numTestObservations;
  size_t numChains = shape.numChains;
  int numSamplesInt = static_cast<int>(numSamples);
  int numChainsInt = static_cast<int>(numChains);
  // One recorded channel: its leading dimensions, then the samples, then a
  // trailing chain dimension when there is more than one chain. A per-draw
  // scalar on a single chain lands as a bare vector - one dimension carries no
  // dim attribute - which is the shape and byte layout every consumer relies
  // on.
  auto allocChannel = [&](SEXPTYPE type,
                          std::initializer_list<size_t> leading) -> SEXP {
    int dims[4];
    int numDims = 0;
    for (size_t extent : leading) dims[numDims++] = static_cast<int>(extent);
    dims[numDims++] = numSamplesInt;
    if (numChains > 1) dims[numDims++] = numChainsInt;
    R_xlen_t total = 1;
    for (int d = 0; d < numDims; ++d) total *= dims[d];
    SEXP arr = PROTECT(Rf_allocVector(type, total));
    if (numDims > 1) {
      SEXP dimExpr = Rf_allocVector(INTSXP, numDims);
      for (int d = 0; d < numDims; ++d) INTEGER(dimExpr)[d] = dims[d];
      Rf_setAttrib(arr, R_DimSymbol, dimExpr);
    }
    UNPROTECT(1);
    return arr;
  };
  // one scalar per draw
  auto allocScalarChannel = [&]() { return allocChannel(REALSXP, {}); };
  // A channel that widens on an inner per-sample axis carries that axis
  // between its leading dimension and the samples. An inner extent of 1 drops
  // the axis, keeping the exact leadingDim x numSamples (x numChains) shape
  // every unwidened model relies on.
  auto allocWideChannel = [&](SEXPTYPE type, size_t leadingDim,
                              size_t innerDim) -> SEXP {
    return innerDim > 1 ? allocChannel(type, {leadingDim, innerDim})
                        : allocChannel(type, {leadingDim});
  };
  // a multi-location combiner (multinomial: K softmax channels) inserts a
  // location dimension between the observations and the samples
  size_t numLocations = shape.numReportedLocations;
  // the varcount channel widens on its own forest axis (K for multinomial's
  // category forests and for a multi-forest amplitude model's, prognostic
  // first), inserting a forest dimension between the predictors and the
  // samples exactly as the fits seam inserts locations
  size_t numVCForests = shape.numVariableCountForests;

  if (numSamples == 0) {
    bartcore::Results empty;
    bool canceled = false, stoppedByCallback = false;
    bartcore_bridge::CapturedError error;
    GetRNGstate();
    captureExceptions(error, [&]() {
      canceled = runHolder(holder, numBurnIn, 0, empty,
                           bartcore_userInterrupted, bartcore::SweepHook(),
                           bartcore::DrawHook(), stoppedByCallback);
    });
    PutRNGstate();
    if (error.nonFiniteSweep) return nonFiniteSweepCarrier(error);
    if (error.failed) Rf_error("%s", error.message);
    if (canceled) bartcore_bridge::raiseInterrupt();
    // a burn-only run returns NULL, or an empty list carrying the tally
    // when a count was slow, the chains whose k grew without bound and the
    // run's close calls
    SEXP carrier = PROTECT(Rf_allocVector(VECSXP, 0));
    attachSlowCountTally(carrier, sampler);
    bool diverged = attachKDivergence(carrier, holder);
    const std::uint64_t closeCalls =
      totalCloseCalls(sampler) - closeCallsBefore;
    attachCloseCalls(carrier, closeCalls);
    UNPROTECT(1);
    if (sampler.slowCountTally().slowCounts == 0 && !diverged &&
        closeCalls == 0)
      return R_NilValue;
    return carrier;
  }

  // ordinal reports its K-1 thresholds in an extra channel appended after ranef;
  // every other family carries none, so the list keeps its 8 slots and byte-for-
  // byte layout. numOrdinalThresholds == 0 off ordinal.
  size_t numOrdinalThresholds = shape.numOrdinalThresholds;
  bool hasOrdinalThresholds = numOrdinalThresholds > 0;
  // heteroscedastic samplers append s.train (+ s.test when test rows exist) as
  // a separately-typed variance channel; gaussian-only, so mutually exclusive
  // with the ordinal threshold slot
  bool hasVariance = shape.hasVarianceForest;
  // a coupling that composes its forests through scalar glue (BCF) appends the
  // per-forest fits and that glue, so one run reports both surfaces and every
  // draw's recombination; every other model appends neither slot and the engine
  // computes nothing for them
  bool hasForestReporting = shape.forestReportingIsDefined;
  size_t numForests = shape.numForests;
  // an nbinom sampler appends its per-draw shape r right after the ordinal
  // threshold slot, so every later conditional slot shifts by it; no family
  // carries both, but the arithmetic composes regardless of that
  bool hasShape = shape.carriesShape;
  // a Student-t error distribution appends its per-draw df nu next, on the
  // same arithmetic; no response carries both, but the count composes
  // regardless
  bool hasResidualDf = shape.carriesResidualDf;
  // a heteroscedastic sampler reports no sigma: its engine holds the scalar
  // fixed, and the per-observation variance channel is the residual scale
  bool hasSigma = !hasVariance;
  int numResultSlots = 5 + (hasSigma ? 1 : 0) +
                       (hasOrdinalThresholds ? 1 : 0) +
                       (hasShape ? 1 : 0) + (hasResidualDf ? 1 : 0) +
                       (hasVariance ? 2 : 0) + (hasForestReporting ? 2 : 0) +
                       (hasCallback ? 1 : 0);

  // several chains add a trailing chain dimension. Every column roots in the
  // protected container the moment it is allocated (installChannel), so there
  // is no hand-counted PROTECT stack to keep in sync with the slot list.
  SEXP resultExpr = PROTECT(Rf_allocVector(VECSXP, numResultSlots));
  // The names vector roots through the container's attribute before the mkChar
  // allocations fill it. Slot order IS install order: a channel claims the next
  // slot and names it in the same step, so the conditional channels need no
  // slot arithmetic and the names cannot drift from the values.
  SEXP namesExpr = Rf_allocVector(STRSXP, numResultSlots);
  Rf_setAttrib(resultExpr, R_NamesSymbol, namesExpr);
  int slot = 0;
  auto installChannel = [&](const char* name, SEXP value) -> SEXP {
    // the value roots first: it is unprotected until it is in the container,
    // and mkChar allocates. That ordering is what keeps it alive; the PROTECT
    // is redundant to it and is what the PROTECT-balance analyzer reads, which
    // does not model rooting by container assignment.
    PROTECT(value);
    SET_VECTOR_ELT(resultExpr, slot, value);
    SET_STRING_ELT(namesExpr, slot++, Rf_mkChar(name));
    UNPROTECT(1);
    return value;
  };

  SEXP sigmaExpr = !hasSigma
    ? R_NilValue
    : installChannel("sigma", allocScalarChannel());
  // a channel the run keeps at all: the existing gate, and then keepFits. A
  // gated-out channel keeps its slot and its name with a null value, exactly
  // as keepTrainingFits = FALSE has always left the training slot.
  bool hasTrain = holder.keepTrainingFits;
  bool hasTest = numTestObservations > 0;
  SEXP trainExpr = installChannel(
    "train", !(hasTrain && keepFits)
               ? R_NilValue
               : allocWideChannel(REALSXP, numObservations, numLocations));
  SEXP testExpr = installChannel(
    "test", !(hasTest && keepFits)
              ? R_NilValue
              : allocWideChannel(REALSXP, numTestObservations, numLocations));
  SEXP varcountExpr = installChannel(
    "varcount", allocWideChannel(INTSXP, numPredictors, numVCForests));
  // k is recorded when the reported forest, or a group sharing one total,
  // draws it under the model as it now stands, which a setLeafPrior can
  // change after creation in either direction
  bool kIsDrawn = shape.kIsSampled;
  SEXP kExpr =
    installChannel("k", !kIsDrawn ? R_NilValue : allocScalarChannel());
  SEXP varprobsExpr = installChannel(
    "varprobs",
    !shape.usesDart ? R_NilValue : allocChannel(REALSXP, {numPredictors}));
  SEXP ordinalThresholdsExpr = !hasOrdinalThresholds
    ? R_NilValue
    : installChannel("thresholds",
                     allocChannel(REALSXP, {numOrdinalThresholds}));
  // one scalar per draw, so the shape channel takes sigma's own shape
  SEXP shapeExpr = !hasShape
    ? R_NilValue
    : installChannel("shape", allocScalarChannel());
  // likewise one scalar per draw, so the df channel takes sigma's shape too
  SEXP residualDfExpr = !hasResidualDf
    ? R_NilValue
    : installChannel("resid.df", allocScalarChannel());
  // the test half keeps its slot and its name with no test rows to fill it
  SEXP varianceTrainExpr = R_NilValue;
  SEXP varianceTestExpr = R_NilValue;
  if (hasVariance) {
    varianceTrainExpr = installChannel(
      "variance",
      !keepFits ? R_NilValue : allocChannel(REALSXP, {numObservations}));
    varianceTestExpr = installChannel(
      "varianceTest", !(hasTest && keepFits)
                        ? R_NilValue
                        : allocChannel(REALSXP, {numTestObservations}));
  }
  SEXP forestFitsExpr = R_NilValue;
  SEXP glueExpr = R_NilValue;
  if (hasForestReporting) {
    // the forest axis is always present here (the channel exists only for a
    // multi-forest coupling), so this is n x numForests x numSamples
    // (x numChains)
    forestFitsExpr = installChannel(
      "forestFits",
      !keepFits ? R_NilValue
                : allocChannel(REALSXP, {numObservations, numForests}));
    // the glue axis is the RAGGED amplitude vector, sum_f q_f long,
    // forest-major within a draw; bcf's q = (1, 2) makes it the 3 rows
    // (a, b0, b1) it shipped with
    glueExpr =
      installChannel("glue", allocChannel(REALSXP, {shape.numAmplitudes}));
  }
  // the compiled callback's values, last, NA wherever it writes none
  SEXP callbackValuesExpr = R_NilValue;
  if (hasCallback) {
    callbackValuesExpr = installChannel(
      "callback", allocChannel(REALSXP, {numCallbackValues}));
    std::fill_n(REAL(callbackValuesExpr), XLENGTH(callbackValuesExpr),
                NA_REAL);
  }
  // GetRNGstate can raise (a malformed .Random.seed under warn = 2), so it
  // precedes the owning buffers and the callback's run below; nothing between
  // here and the run touches R's stream
  GetRNGstate();
  std::vector<std::uint32_t> variableCounts(numPredictors * numVCForests *
                                            numSamples * numChains);

  // the callback's run and its registration live in this frame for as long as
  // the run does, the engine hook borrowing both
  std::optional<bartcore_bridge::FitCallbackRun> callbackRun;
  bartcore_bridge::ShippedDrawHook drawHook;
  if (hasCallback) {
    callbackRun.emplace(callbackExpr, numCallbackValues,
                        REAL(callbackValuesExpr), numSamples, numChains,
                        firstCallbackDraw);
    drawHook.set(&bartcore_bridge::FitCallbackRun::call, &*callbackRun,
                 callbackChannels);
  }

  bartcore::Results results;
  results.sigma = hasSigma ? REAL(sigmaExpr) : NULL;
  // a channel the run does not keep is null: the engine fills a callback's
  // named channels from its own one-draw scratch (provideObserverScratch) and
  // computes nothing for the rest, test predictions included
  results.trainingFits = hasTrain && keepFits ? REAL(trainExpr) : NULL;
  results.testFits = hasTest && keepFits ? REAL(testExpr) : NULL;
  results.variableCounts = variableCounts.data();
  results.k = kIsDrawn ? REAL(kExpr) : NULL;
  results.splitProbabilities = shape.usesDart ? REAL(varprobsExpr) : NULL;
  // one per-observation fits channel per reported location; 1 for every
  // additive model, K for multinomial. The location stride drives the
  // chain-major slabbing (multiple chains).
  results.numReportedLocations = numLocations;
  // one varcount slab per reported forest; 1 for a single-forest model, K for
  // multinomial's per-category counts and for a multi-forest amplitude model's
  // per-forest counts. Drives the chain-major varcount stride. The R run bridge
  // is the surface that OPTS IN to the widened channel; a caller leaving the
  // field at its default 1 (the flat C API) keeps the single prognostic slab.
  results.numVariableCountForests = numVCForests;
  // K-1 thresholds per sample for ordinal, none otherwise; drives the
  // chain-major threshold stride
  results.ordinalThresholds =
    hasOrdinalThresholds ? REAL(ordinalThresholdsExpr) : NULL;
  results.numOrdinalThresholds = numOrdinalThresholds;
  // the shape r each draw is conditioned on; null off nbinom, which is the
  // guard storeSample's write shares
  results.shape = hasShape ? REAL(shapeExpr) : NULL;
  // the residual df nu each draw is conditioned on; null off a Student-t error
  // distribution, the guard storeSample's write shares
  results.residualDf = hasResidualDf ? REAL(residualDfExpr) : NULL;
  results.varianceFits =
    hasVariance && keepFits ? REAL(varianceTrainExpr) : NULL;
  results.varianceTestFits =
    hasVariance && hasTest && keepFits ? REAL(varianceTestExpr) : NULL;
  // each forest's own internal-scale fits and the (a, b0, b1) that recombines
  // them, per draw; both null unless the coupling defines the channels. The
  // glue is three doubles a draw, so it is kept either way.
  results.forestFits =
    hasForestReporting && keepFits ? REAL(forestFitsExpr) : NULL;
  results.glue = hasForestReporting ? REAL(glueExpr) : NULL;

  bool stoppedByCallback = false;
  bool canceled = false;
  bartcore_bridge::CapturedError error;
  captureExceptions(error, [&]() {
    canceled = runHolder(holder, numBurnIn, numSamples, results,
                         bartcore_userInterrupted, bartcore::SweepHook(),
                         drawHook.engineHook(), stoppedByCallback);
  });
  if (!error.failed && !canceled) {
    int* varcountOut = INTEGER(varcountExpr);
    for (size_t i = 0;
         i < numPredictors * numVCForests * numSamples * numChains; ++i)
      varcountOut[i] = static_cast<int>(variableCounts[i]);
  }
  // freed by hand before anything below can longjmp (PutRNGstate and the
  // tallies allocate, and every exit path raises): a longjmp runs no
  // destructor in this frame
  bartcore_bridge::CapturedError callbackFailure;
  if (callbackRun) callbackRun->takeFailure(callbackFailure);
  std::vector<std::uint32_t>().swap(variableCounts);
  PutRNGstate();
  // the sweep check's stop is handed back for R to raise with the call the
  // user made; every other failure is raised here
  if (error.nonFiniteSweep) {
    SEXP carrier = nonFiniteSweepCarrier(error);
    UNPROTECT(1);
    return carrier;
  }
  if (error.failed) Rf_error("%s", error.message);
  if (canceled) {
    // a stop the callback asked for is not an interrupt, and the two are told
    // apart the way the sweep-callback entry tells its own stop from one: the
    // sampler reports which arm set the flag; the callback's is a failure
    if (stoppedByCallback)
      Rf_errorcall(R_NilValue, "%s", callbackFailure.message);
    bartcore_bridge::raiseInterrupt();
  }

  // a GP fit's fallback census, as an attribute rather than a result slot:
  // every existing consumer of this list reads it by name, and a leaf model
  // with no size cap has nothing to report, so the attribute is absent
  // everywhere but a GP fit
  bartcore::GPFallbackTally tally = sampler.gpFallbackTally();
  if (tally.evaluations > 0) {
    SEXP tallyExpr = PROTECT(Rf_allocVector(REALSXP, 2));
    REAL(tallyExpr)[0] = static_cast<double>(tally.evaluations);
    REAL(tallyExpr)[1] = static_cast<double>(tally.fallbacks);
    SEXP tallyNames = PROTECT(Rf_allocVector(STRSXP, 2));
    SET_STRING_ELT(tallyNames, 0, Rf_mkChar("evaluations"));
    SET_STRING_ELT(tallyNames, 1, Rf_mkChar("fallbacks"));
    Rf_setAttrib(tallyExpr, R_NamesSymbol, tallyNames);
    Rf_setAttrib(resultExpr, Rf_install("gp.fallback"), tallyExpr);
    UNPROTECT(2);
  }
  attachSlowCountTally(resultExpr, sampler);
  attachKDivergence(resultExpr, holder);
  attachCloseCalls(resultExpr, totalCloseCalls(sampler) - closeCallsBefore);

  UNPROTECT(1);
  return resultExpr;
}

// An embedded Gibbs loop's driver: one run with a per-sweep R closure in
// place of a run(0, 1) per kept sample. results is a named list of caller-owned
// per-sweep buffers the engine fills (sigma, train, test, k, varprobs reals; an
// integer varcount whose storage aliases the engine's uint32 slots, valid
// because variable-use counts never approach 2^31); a null slot skips that
// channel, and a given one must be of its channel's type and length. Single
// chain only, so the closure runs inline. The buffers' strides are fixed at
// the run's start, so a closure that changes the number of observations or
// test observations stops the run with an error; one that keeps both may
// change the data.
//
// No GetRNGstate/PutRNGstate: the chain's generator never touches R's stream,
// while the closure may draw from it, so R must own .Random.seed throughout.
// Every R call a sweep makes, building the call included, runs under
// R_ToplevelExec so no jump crosses Chain::run's C++ frames; a jump becomes a
// cooperative stop, re-raised once the run has returned.
struct SweepCall {
  SEXP callback;
  SEXP rho;
  int sweepIndex;
  bool stop;
};
static void evalSweepCallback(void* data) {
  SweepCall& frame = *static_cast<SweepCall*>(data);
  // the engine counts sweeps from 0; the R function is passed the sweep
  // counted from 1
  SEXP index = PROTECT(Rf_ScalarInteger(frame.sweepIndex + 1));
  SEXP call = PROTECT(Rf_lang2(frame.callback, index));
  SEXP res = Rf_eval(call, frame.rho);
  frame.stop = res != R_NilValue && Rf_asLogical(res) == TRUE;
  UNPROTECT(2);
}

// The closure as the engine's sweep hook, through its context. It reaches the
// sampler through R methods rather than the chain view, which the single-chain
// refusal keeps on the calling thread; why it stopped is read from here once
// the run returns.
struct SweepClosure {
  SEXP callback;
  SEXP rho;
  const bartcore::SamplerBase& sampler;
  std::size_t numObservations, numTestObservations;
  bool errored;       // a jump left the closure (R_ToplevelExec)
  bool shapeChanged;  // the closure changed n or nTest
};
static int callSweepClosure(void* context, bartcore::ChainView&, std::size_t,
                            std::size_t sweepIndex, bool) {
  SweepClosure& closure = *static_cast<SweepClosure*>(context);
  SweepCall frame{closure.callback, closure.rho, static_cast<int>(sweepIndex),
                  false};
  if (R_ToplevelExec(evalSweepCallback, &frame) == FALSE) {
    closure.errored = true;
    return 1;
  }
  // the hook runs before the sweep, so a stop here stores nothing at the
  // strides the new counts no longer fit
  bartcore::SamplerShape now = closure.sampler.shape();
  if (now.numObservations != closure.numObservations ||
      now.numTestObservations != closure.numTestObservations) {
    closure.shapeChanged = true;
    return 1;
  }
  return frame.stop ? 1 : 0;
}

// A caller-owned result buffer, null or of type and length perDraw x
// numDraws: the engine writes through it unchecked.
static void checkSweepBuffer(SEXP expr, const char* name, SEXPTYPE type,
                             size_t perDraw, size_t numDraws) {
  if (Rf_isNull(expr)) return;
  if (TYPEOF(expr) != type ||
      static_cast<size_t>(Rf_xlength(expr)) != perDraw * numDraws)
    Rf_error("results$%s must be a %s vector of length %lu (%lu per draw x "
             "%lu draws)", name, type == INTSXP ? "integer" : "double",
             static_cast<unsigned long>(perDraw * numDraws),
             static_cast<unsigned long>(perDraw),
             static_cast<unsigned long>(numDraws));
}

SEXP bartcore_runWithCallback(SEXP ptrExpr, SEXP numBurnInExpr,
                              SEXP numSamplesExpr, SEXP resultsExpr,
                              SEXP callbackExpr, SEXP rhoExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerBase& sampler(*holder.sampler);
  bartcore::SamplerShape shape = sampler.shape();
  if (shape.numChains != 1)
    Rf_error("a run with a draw callback requires a single chain");
  if (!Rf_isFunction(callbackExpr)) Rf_error("callback must be a function");

  size_t numBurnIn, numSamples;
  readRunCounts(numBurnInExpr, numSamplesExpr, numBurnIn, numSamples);

  SEXP sigmaExpr = rc_getListElement(resultsExpr, "sigma");
  SEXP trainExpr = rc_getListElement(resultsExpr, "train");
  SEXP testExpr = rc_getListElement(resultsExpr, "test");
  SEXP varcountExpr = rc_getListElement(resultsExpr, "varcount");
  SEXP kExpr = rc_getListElement(resultsExpr, "k");
  SEXP varprobsExpr = rc_getListElement(resultsExpr, "varprobs");
  // the strides are fixed for the run from these counts (Sampler::run)
  size_t numLocations = shape.numReportedLocations;
  checkSweepBuffer(sigmaExpr, "sigma", REALSXP, 1, numSamples);
  checkSweepBuffer(kExpr, "k", REALSXP, 1, numSamples);
  checkSweepBuffer(trainExpr, "train", REALSXP,
                   shape.numObservations * numLocations, numSamples);
  checkSweepBuffer(testExpr, "test", REALSXP,
                   shape.numTestObservations * numLocations, numSamples);
  checkSweepBuffer(varcountExpr, "varcount", INTSXP, shape.numPredictors,
                   numSamples);
  checkSweepBuffer(varprobsExpr, "varprobs", REALSXP, shape.numPredictors,
                   numSamples);

  bartcore::Results results;
  results.sigma = Rf_isNull(sigmaExpr) ? NULL : REAL(sigmaExpr);
  results.trainingFits = Rf_isNull(trainExpr) ? NULL : REAL(trainExpr);
  results.testFits = Rf_isNull(testExpr) ? NULL : REAL(testExpr);
  results.variableCounts = Rf_isNull(varcountExpr)
    ? NULL : reinterpret_cast<uint32_t*>(INTEGER(varcountExpr));
  results.k = Rf_isNull(kExpr) ? NULL : REAL(kExpr);
  results.splitProbabilities = Rf_isNull(varprobsExpr) ? NULL : REAL(varprobsExpr);
  // single chain here, so the location stride only shapes the fits buffers the
  // caller allocated; 1 for every model today (n x numSamples)
  results.numReportedLocations = numLocations;
  // the caller-owned varcount buffer is single-slab, so the count is PINNED
  // to 1 here rather than read off the shape: the layout is then true at this
  // site whatever a future slice widens upstream, and no upstream guard is
  // load-bearing for MEMORY SAFETY. A multi-forest sampler that ever reached
  // here would report its prognostic forest, exactly as the flat C API does.
  results.numVariableCountForests = 1;

  SweepClosure closure{callbackExpr, rhoExpr, sampler, shape.numObservations,
                       shape.numTestObservations, false, false};
  bool canceled = false, stoppedByCallback = false;
  bartcore_bridge::CapturedError error;
  captureExceptions(error, [&]() {
    canceled = runHolder(holder, numBurnIn, numSamples, results,
                         bartcore_userInterrupted,
                         bartcore::SweepHook{&callSweepClosure, &closure},
                         bartcore::DrawHook(), stoppedByCallback);
  });
  // the closure's own error before what else the run refused
  if (closure.errored) Rf_error("error evaluating the sweep callback");
  if (error.failed) Rf_error("%s", error.message);
  if (closure.shapeChanged)
    Rf_error("the sweep callback changed the number of observations or test "
             "observations, which a run's result buffers are sized by; change "
             "them between runs");
  if (canceled && !stoppedByCallback) bartcore_bridge::raiseInterrupt();
  return R_NilValue;
}

// Both prior draws refuse from the bottom of the grow recursion, by throwing:
// the engine never raises into R, so the exception unwinds its frames and the
// raise happens here, with R's stream handed back first - a longjmp out of the
// bracket would leave it checked out.
SEXP bartcore_sampleTreesFromPrior(SEXP ptrExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore_bridge::CapturedError error;
  GetRNGstate();
  captureExceptions(error, [&]() { holder.sampler->sampleTreesFromPrior(); });
  PutRNGstate();
  if (error.failed) Rf_error("%s", error.message);
  return R_NilValue;
}

SEXP bartcore_sampleLeafParametersFromPrior(SEXP ptrExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore_bridge::CapturedError error;
  GetRNGstate();
  captureExceptions(error,
                    [&]() { holder.sampler->sampleNodeParametersFromPrior(); });
  PutRNGstate();
  if (error.failed) Rf_error("%s", error.message);
  return R_NilValue;
}

// The variance forest's prior draw. A homoscedastic sampler has no variance
// forest and the engine returns without drawing, so the entry is a no-op there
// rather than a refusal: a caller sweeping every family calls it
// unconditionally, and a family that cannot be heteroscedastic is not an error
// to ask.
SEXP bartcore_sampleVarianceForestFromPrior(SEXP ptrExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore_bridge::CapturedError error;
  GetRNGstate();
  captureExceptions(
    error, [&]() { holder.sampler->sampleVarianceForestFromPrior(); });
  PutRNGstate();
  if (error.failed) Rf_error("%s", error.message);
  return R_NilValue;
}

// The engine draw and its result list, unprotected, for
// bartcore_sampleHyperparametersFromPrior; every C++ object it makes is gone
// when it returns. Sets attemptsMade to the joint draws the engine made.
static SEXP drawHyperparametersFromPrior(BartcoreHolder& holder,
                                         int maxForestAttempts,
                                         std::size_t& attemptsMade) {
  bartcore_bridge::CapturedError error;
  bartcore::PriorHyperparameterDraw drawn;
  GetRNGstate();
  captureExceptions(error, [&]() {
    drawn = holder.sampler->sampleHyperparametersFromPrior(
      static_cast<std::size_t>(maxForestAttempts));
  });
  PutRNGstate();
  if (error.failed) Rf_error("%s", error.message);

  const char* names[] = {"forests.drawn", "attempts", "k",
                         "split.probabilities", "residual.df", "shape",
                         "thresholds", ""};
  SEXP resultExpr = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(resultExpr, 0, Rf_ScalarLogical(drawn.forestsDrawn));
  SET_VECTOR_ELT(resultExpr, 1,
                 Rf_ScalarInteger(static_cast<int>(drawn.forestAttempts)));
  auto realVector = [](const std::vector<double>& values) {
    SEXP valuesExpr =
      Rf_allocVector(REALSXP, static_cast<R_xlen_t>(values.size()));
    if (!values.empty())
      std::memcpy(REAL(valuesExpr), values.data(),
                  values.size() * sizeof(double));
    return valuesExpr;
  };
  SET_VECTOR_ELT(resultExpr, 2, realVector(drawn.k));
  if (!drawn.splitProbabilities.empty())
    SET_VECTOR_ELT(resultExpr, 3, realVector(drawn.splitProbabilities));
  if (!std::isnan(drawn.residualDf))
    SET_VECTOR_ELT(resultExpr, 4, Rf_ScalarReal(drawn.residualDf));
  if (!std::isnan(drawn.shape))
    SET_VECTOR_ELT(resultExpr, 5, Rf_ScalarReal(drawn.shape));
  if (!drawn.thresholds.empty())
    SET_VECTOR_ELT(resultExpr, 6, realVector(drawn.thresholds));
  attemptsMade = drawn.forestAttempts;
  UNPROTECT(1);
  return resultExpr;
}

// The hyperparameters' prior draw samplePriorPredictive makes before each
// sample's leaves (Chain::sampleHyperparametersFromPrior). maxForestAttemptsExpr
// is the number of joint DART draws of the split weights and the trees the
// call may make, 0 to leave both as they are. Returns the first chain's
// list(forests.drawn, attempts, k, split.probabilities, residual.df, shape,
// thresholds): whether the trees were drawn with the weights, the draws that
// took, each forest's k, then the DART weights, the Student-t df, the
// negative-binomial shape and the ordinal cutpoints in force, each NULL where
// the sampler has none. A call whose joint draws are all refused draws nothing
// else, so repeating it until one is held gives the same draw at every
// maxForestAttemptsExpr above 0. A call that made a joint draw polls for an
// interrupt once the draw is done, the sampler then holding every tree it
// carries and no C++ object left in this frame, and raises it there.
SEXP bartcore_sampleHyperparametersFromPrior(SEXP ptrExpr,
                                             SEXP maxForestAttemptsExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  int maxForestAttempts = Rf_asInteger(maxForestAttemptsExpr);
  if (maxForestAttempts == NA_INTEGER || maxForestAttempts < 0)
    Rf_error("the number of forest attempts must be a non-negative integer");
  std::size_t attemptsMade = 0;
  SEXP resultExpr = PROTECT(
    drawHyperparametersFromPrior(holder, maxForestAttempts, attemptsMade));
  if (attemptsMade > 0 && bartcore_bridge::userInterrupted())
    bartcore_bridge::raiseInterrupt();
  UNPROTECT(1);
  return resultExpr;
}

SEXP bartcore_growFromRoot(SEXP ptrExpr, SEXP numSweepsExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  // constant leaf only in v1 (the scan's closed-form marginal); the R-level
  // method refuses first, this is the engine-side backstop
  if (shape.numLeafCovariates != 0 || shape.usesFunctionLeaves)
    Rf_error("grow-from-root warm start is only available for the "
             "constant-leaf model");
  int numSweeps = Rf_asInteger(numSweepsExpr);
  if (numSweeps == NA_INTEGER || numSweeps <= 0)
    Rf_error("n.sweeps must be a positive integer");
  bartcore_bridge::CapturedError error;
  GetRNGstate();
  captureExceptions(error, [&]() {
    holder.sampler->growFromRoot(static_cast<size_t>(numSweeps));
  });
  PutRNGstate();
  if (error.nonFiniteSweep) return nonFiniteSweepCarrier(error);
  if (error.failed) Rf_error("%s", error.message);
  return R_NilValue;
}

SEXP bartcore_setOffset(SEXP ptrExpr, SEXP offsetExpr, SEXP updateScaleExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  int updateScale = Rf_asLogical(updateScaleExpr);
  refuseMultiForestResponseMutation(*holder.sampler, "$setOffset",
                                    ResponseConduit::offset, updateScale);
  refuseSavedGPDrawReanchor(*holder.sampler, "$setOffset", updateScale);
  if (!Rf_isNull(offsetExpr) &&
      (!Rf_isReal(offsetExpr) ||
       static_cast<size_t>(Rf_xlength(offsetExpr)) != shape.numObservations))
    Rf_error("length of replacement offset is not equal to number of observations");
  const double* offset = Rf_isNull(offsetExpr) ? NULL : REAL(offsetExpr);
  refuseNonFinite(offset, shape.numObservations, "$setOffset", "offset");
  return firstScaleKept(
    holder, holder.sampler->setOffset(
              adoptVector(holder.ownedOffset, offset, shape.numObservations),
              updateScale == TRUE));
}

// A null status is the response-only call, bit for bit. A non-null one is the
// aft censoring structure, installed FIRST so the response change that follows
// rebuilds the bounds and the working response once for both; nothing is
// drawn, and the engine copies what it needs, so nothing is retained. Every check runs before
// either install, so the pair is one transaction.
SEXP bartcore_setResponse(SEXP ptrExpr, SEXP yExpr, SEXP updateScaleExpr,
                          SEXP statusExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  int updateScale = Rf_asLogical(updateScaleExpr);
  refuseBinomialResponseSwap(shape, "$setResponse");
  refuseMultiForestResponseMutation(*holder.sampler, "$setResponse",
                                    ResponseConduit::response, updateScale);
  refuseSavedGPDrawReanchor(*holder.sampler, "$setResponse", updateScale);
  refuseChainOffsetRederivation(*holder.sampler, "$setResponse", updateScale);
  if (!Rf_isReal(yExpr) ||
      static_cast<size_t>(Rf_xlength(yExpr)) != shape.numObservations)
    Rf_error("y must be of length equal to %lu",
             static_cast<unsigned long>(shape.numObservations));
  bartcore_bridge::refuseSwappedResponse(*holder.sampler, REAL(yExpr),
                                         "$setResponse");
  const double* status = NULL;
  if (!Rf_isNull(statusExpr)) {
    if (shape.family != bartcore::ResponseFamily::aft)
      Rf_error("survival status supplied for a non-aft response family");
    status = validateSurvivalStatus(statusExpr, shape.numObservations);
  }
  if (status != NULL) holder.sampler->setSurvivalStatus(status);
  bartcore::ResponseUpdateResult result = holder.sampler->setResponse(
    adoptVector(holder.ownedResponse, REAL(yExpr), shape.numObservations),
    updateScale == TRUE);
  return firstScaleKept(holder, result);
}

SEXP bartcore_setSigma(SEXP ptrExpr, SEXP sigmaExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  refusePinnedSigmaChange(*holder.sampler, "$setSigma");
  holder.sampler->setSigma(Rf_asReal(sigmaExpr));
  return R_NilValue;
}

// The columns the sampler can hold a missing value in, as the data object
// records them: a logical per predictor, or NULL where no column can.
SEXP bartcore_getMissingSeen(SEXP ptrExpr) {
  const std::vector<std::uint8_t>& flags(
    holderFromExpression(ptrExpr).sampler->data().hasMissing);
  bool any = false;
  for (std::uint8_t flag : flags) any = any || flag != 0;
  if (!any) return R_NilValue;
  SEXP resultExpr = PROTECT(Rf_allocVector(LGLSXP, flags.size()));
  for (size_t j = 0; j < flags.size(); ++j)
    LOGICAL(resultExpr)[j] = flags[j] != 0 ? TRUE : FALSE;
  UNPROTECT(1);
  return resultExpr;
}

// setData's choice for the grid, as R resolves it: "value" and "position"
// derive it and say where the splits go, "none" keeps the sampler's, and
// "record" takes the data object's. R resolves the word, so any other value
// is a caller that is not the package.
static bartcore::DerivedValueChoice gridChoiceFromExpression(
    SEXP choiceExpr, bartcore::SplitPlacement& placement) {
  const char* choice = TYPEOF(choiceExpr) == STRSXP &&
      Rf_xlength(choiceExpr) == 1 ? CHAR(STRING_ELT(choiceExpr, 0)) : "";
  placement = std::strcmp(choice, "position") == 0
    ? bartcore::SplitPlacement::byPosition : bartcore::SplitPlacement::byValue;
  if (std::strcmp(choice, "value") == 0 || std::strcmp(choice, "position") == 0)
    return bartcore::DerivedValueChoice::derive;
  if (std::strcmp(choice, "none") == 0)
    return bartcore::DerivedValueChoice::keep;
  if (std::strcmp(choice, "record") != 0)
    Rf_error("$setData: unrecognized choice for the cut points");
  return bartcore::DerivedValueChoice::supply;
}
// setData's choice for the range or the standardization, as R resolves it:
// "derive", "keep" the sampler's, or the data object's "record".
static bartcore::DerivedValueChoice derivedValueChoiceFromExpression(
    SEXP choiceExpr, const char* what) {
  const char* choice = TYPEOF(choiceExpr) == STRSXP &&
      Rf_xlength(choiceExpr) == 1 ? CHAR(STRING_ELT(choiceExpr, 0)) : "";
  if (std::strcmp(choice, "derive") == 0)
    return bartcore::DerivedValueChoice::derive;
  if (std::strcmp(choice, "keep") == 0)
    return bartcore::DerivedValueChoice::keep;
  if (std::strcmp(choice, "record") != 0)
    Rf_error("$setData: unrecognized choice for the %s", what);
  return bartcore::DerivedValueChoice::supply;
}

// Whether the standardization record parsed into \p data is the one \p held
// records: centers and scales as an install compares a saved gp draw's
// (bartcore::standardizationIsHeld), and lengthscales equal where the leaf
// derived its own. A record without them derives them, which is a change.
static bool standardizationRecordIsHeld(const ParsedData& data,
                                        const bartcore::DerivedRecords& held) {
  if (!bartcore::standardizationIsHeld(data.suppliedLeafCenters,
                                       data.suppliedLeafScales,
                                       held.leafCenters, held.leafScales))
    return false;
  return held.leafLengthscales.empty() ||
         data.suppliedLeafLengthscales == held.leafLengthscales;
}

SEXP bartcore_setData(SEXP ptrExpr, SEXP dataExpr, SEXP updateCutPointsExpr,
                      SEXP updateScaleExpr, SEXP updateStandardizationExpr,
                      SEXP activeExpr, SEXP tooFewUnitsExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerBase& sampler(*holder.sampler);
  bartcore::SamplerShape shape = sampler.shape();
  refusePredictorMutation(sampler, "$setData");
  // a coupling that owns its counts takes new rows with their counts; every
  // other coupling of several forests fixes its data
  const bool ownsCounts = shape.supportsCountsMutation;
  if (!ownsCounts) refuseMultiForestMutation(sampler, "$setData");
  // the whole-data conduit may change the number of observations, which the
  // status is stated over, so it stays refused; the response conduit takes a
  // status of its own at a fixed n
  if (shape.family == bartcore::ResponseFamily::aft)
    Rf_error("aft (survival) models fix the censoring structure at creation "
             "on the whole-data conduit, whose replacement may change the "
             "number of observations the status is stated over; change the "
             "censoring with setResponse(y, status = ) instead");
  if (!Rf_inherits(dataExpr, "dbartsData"))
    Rf_error("$setData: 'data' is not of class 'dbartsData'");

  return unwindProtect([&, data = ParsedData{},
                       block = std::vector<double>{},
                       held = bartcore::DerivedRecords{},
                       ownedResponse = std::vector<double>{},
                       ownedWeights = std::vector<double>{},
                       ownedOffset = std::vector<double>{},
                       ownedTestOffset = std::vector<double>{},
                       ownedBinomialTrials = std::vector<double>{},
                       counts = std::vector<int>{},
                       countTrials = std::vector<int>{},
                       categoryOffset = std::vector<double>{},
                       categoryTestOffset = std::vector<double>{},
                       refused =
                         std::optional<bartcore::LeafStandardizationError>{},
                       failure = std::string{}]() mutable -> SEXP {
    parseData(data, dataExpr);
    // a multinomial sampler's new data state its n x K counts and its
    // category offsets, the number of rows free, and its weights are counts
    // of its rows; a binomial sampler's state its successes and failures; a
    // binary one's state none
    if (ownsCounts) {
      size_t K = shape.numReportedLocations;
      SEXP countsExpr = bartcore_bridge::readNullableSlot(dataExpr, "counts");
      if (Rf_isNull(countsExpr))
        Rf_error("$setData: a multinomial sampler's data carry its response "
                 "as the n x K count matrix, which 'newData' does not");
      bartcore_bridge::parseMultinomialCounts(
        countsExpr, data.numObservations, K, counts, countTrials, "$setData");
      bartcore_bridge::refuseMultinomialFlatOffsets(data);
      bartcore_bridge::enforceMultinomialWeightPolicy(
        data.weights, data.numObservations, countTrials.data(), "$setData");
      dropUnitWeights(data);
      // empty where the data carry none, which is the sampler's record of
      // having none (bartcore_setTestPredictor reads it)
      parseCategoryOffset(
        bartcore_bridge::readNullableSlot(dataExpr, "offset.category"),
        data.numObservations, K, categoryOffset, "$setData");
      parseCategoryTestOffset(
        bartcore_bridge::readNullableSlot(dataExpr, "offset.category.test"),
        data.numTestObservations, K, categoryTestOffset, "$setData");
    } else if (shape.holdsTrials) {
      parseBinomialCounts(data, dataExpr, "$setData");
      if (data.binomialTrials.empty())
        Rf_error("$setData: a binomial sampler's data carry its response as "
                 "the n x 2 counts of successes and failures, which 'newData' "
                 "does not");
    } else if (shape.family == bartcore::ResponseFamily::logistic &&
               !Rf_isNull(
                 bartcore_bridge::readNullableSlot(dataExpr, "counts"))) {
      Rf_error("$setData: 'newData' carries counts of successes and "
               "failures, which a sampler created on a binary response does "
               "not take; make a new sampler");
    }
    const double* newTrials =
      data.binomialTrials.empty() ? NULL : data.binomialTrials.data();
    if (data.xIsSparse || data.xIsMixed)
      Rf_error("$setData: requires a dense predictor matrix; sparse "
               "predictors fix the design at creation");
    // the whole-data replacement is a single column-major block on both sides
    // of the C boundary, so a view whose host split its dense storage across
    // the two channels is materialized once here
    if (data.predictors.hasSplitDenseChannels()) {
      block.resize(data.numObservations * data.numPredictors);
      bartcore::materializePredictorSource(data.predictors,
                                           data.columnTypes.data(), 0,
                                           data.numObservations, block.data());
      data.predictors.denseValues = block.data();
      data.predictors.denseCodes = NULL;
      data.predictors.denseChannels = NULL;
    }
    if (data.testIsMixed)
      Rf_error("$setData: requires a dense test matrix; a sparse test "
               "set fixes the design at creation");

    if (data.numPredictors != shape.numPredictors)
      Rf_error("$setData: requires the same predictors");
    // the whole-data conduit carries the weight policy too, and had NO
    // backstop of its own: it feeds LogisticResponse::setData's cold start
    // directly, where a zero or negative count becomes a phantom row carrying
    // a full PG(1, psi) precision. Replacement data given WITHOUT weights is
    // unweighted, exactly as at creation and as it is for gaussian - for
    // logistic that reads as single-trial rows, unit counts. A multinomial
    // sampler, which reports the logistic family, held its weights and its
    // counts to its own rules above, and its y is unread.
    if (data.weights != NULL && !ownsCounts) {
      refuseBinaryWeightChange(sampler);
      enforceBinaryWeightPolicy(shape.family, data.weights,
                                data.numObservations, "$setData");
      if (dropsUnitWeights(shape)) dropUnitWeights(data);
    }
    // the whole-data conduit swaps y too, so it carries the same support rule
    if (!ownsCounts)
      validateResponseSupport(shape.family, shape.numOrdinalThresholds + 1,
                              data.y, data.numObservations,
                              "$setData", newTrials);
    bartcore_bridge::refuseWeightedTrialsOverCap(
      "$setData", data.weights, newTrials, data.numObservations);
    // and the counts' cap, r kept across the swap
    if (shape.family == bartcore::ResponseFamily::nbinom)
      bartcore_bridge::refuseWeightedCountsOverCap(
        "$setData", data.weights, data.y, data.numObservations,
        sampler.shapeParameter(0), shape.drawsShape);
    for (size_t j = 0; j < data.numPredictors; ++j) {
      // the kind fixes the grid, so a replacement that changes it is a
      // different design rather than new values for this one
      if (data.columnTypes[j] != sampler.data().types[j])
        Rf_error("$setData: requires the same predictor types");
      if (!sampler.data().isFactor(j)) continue;
      // level counts are fixed at creation on either factor kind; new values
      // must be existing codes, in the training and test data both
      const char* message =
        sampler.data().splitsBySubset(j)
          ? "categorical predictor values must be existing category codes"
          : "ordered factor predictor values must be existing level codes";
      for (size_t i = 0; i < data.numObservations; ++i)
        if (!sampler.data().categoricalValueIsValid(
              j, data.predictors.denseValues[i + j * data.numObservations]))
          Rf_error("%s", message);
      for (size_t i = 0; i < data.numTestObservations; ++i)
        if (!sampler.data().categoricalValueIsValid(
              j,
              data.testPredictors.denseValues[i +
                                              j * data.numTestObservations]))
          Rf_error("%s", message);
    }

    // the swap conduits' finiteness rule, ahead of anything installed
    refuseNonFinite(data.y, data.numObservations, "$setData", "response");
    refuseNonFinite(data.offset, data.numObservations, "$setData", "offset");

    // each derived value derived, kept or taken from the data object's
    // record; R has held the record to the data, so a misfit here is a
    // caller that is not the package. The records are the closure's, since
    // the refusals below raise while they are read.
    held.withGrids = false;
    sampler.derivedRecords(held);
    bartcore::DataReplacement replacement;
    replacement.grid =
      gridChoiceFromExpression(updateCutPointsExpr, replacement.placement);
    if (replacement.grid == bartcore::DerivedValueChoice::supply) {
      if (data.suppliedCutPoints.empty())
        Rf_error("$setData: the data carry no 'cutPoints' record");
      replacement.suppliedGrid = suppliedCutGridOf(data);
    }
    // the record R chose for the sampler: what the grid is derived at, now and
    // by any later refresh
    replacement.maxNumCuts = data.maxNumCuts.data();
    replacement.useQuantiles = data.useQuantiles;
    replacement.standardization = derivedValueChoiceFromExpression(
      updateStandardizationExpr, "standardization");
    if (replacement.standardization == bartcore::DerivedValueChoice::supply) {
      if (data.suppliedLeafCenters.size() != held.leafCenters.size() ||
          held.leafCenters.empty())
        Rf_error("$setData: the data's 'standardization' record does not fit "
                 "the sampler's leaf covariates");
      replacement.suppliedStandardization.centers =
        data.suppliedLeafCenters.data();
      replacement.suppliedStandardization.scales =
        data.suppliedLeafScales.data();
      if (!data.suppliedLeafLengthscales.empty())
        replacement.suppliedStandardization.lengthscales =
          data.suppliedLeafLengthscales.data();
    }
    // a family that reads no range has none to derive or keep
    replacement.range =
      derivedValueChoiceFromExpression(updateScaleExpr, "response range");
    if (!held.hasRange) replacement.range = bartcore::DerivedValueChoice::derive;
    if (replacement.range == bartcore::DerivedValueChoice::supply) {
      SEXP rangeSymbol = Rf_install("response.range");
      SEXP rangeExpr = R_has_slot(dataExpr, rangeSymbol)
        ? R_do_slot(dataExpr, rangeSymbol) : R_NilValue;
      bool count = shape.family == bartcore::ResponseFamily::nbinom;
      if (!Rf_isReal(rangeExpr) || Rf_xlength(rangeExpr) != 2 ||
          !std::isfinite(REAL(rangeExpr)[0]) ||
          !std::isfinite(REAL(rangeExpr)[1]) ||
          REAL(rangeExpr)[1] < REAL(rangeExpr)[0] ||
          (count && REAL(rangeExpr)[1] == REAL(rangeExpr)[0]))
        Rf_error("the data's response.range record must be two finite "
                 "numbers, the second %s the first",
                 count ? "above" : "not below");
      replacement.rangeMin = REAL(rangeExpr)[0];
      replacement.rangeMax = REAL(rangeExpr)[1];
    }
    // a saved gp draw replays only under the standardization and the range
    // it was drawn with, so a call that derives either, or takes one other
    // than the sampler's, is refused; the grid never is, a saved draw holding
    // its thresholds by value
    if (bartcore_bridge::holdsSavedGPDraws(shape)) {
      bool changes =
        replacement.standardization == bartcore::DerivedValueChoice::derive ||
        (replacement.standardization == bartcore::DerivedValueChoice::supply &&
         !standardizationRecordIsHeld(data, held)) ||
        (replacement.range == bartcore::DerivedValueChoice::derive &&
         held.hasRange) ||
        (replacement.range == bartcore::DerivedValueChoice::supply &&
         (replacement.rangeMin != held.rangeMin ||
          replacement.rangeMax != held.rangeMax));
      if (changes)
        Rf_error("$setData: 'newData' cannot change the covariate "
                 "standardization or the response range of a sampler with gp "
                 "leaves that holds saved draws: a saved gp draw replays only "
                 "under the ones it was drawn with. Pass "
                 "updateStandardization = FALSE and updateScale = FALSE to keep "
                 "the sampler's, or make a new sampler");
    }

    // the mask the caller installs once the replacement is in, read for the
    // rows a derived range and a derived leaf standardization are taken over
    if (!Rf_isNull(activeExpr)) {
      if (!Rf_isReal(activeExpr) ||
          static_cast<size_t>(Rf_xlength(activeExpr)) != data.numObservations)
        Rf_error("$setData: the active-row mask must hold one number for "
                 "each observation");
      replacement.activeRows = REAL(activeExpr);
    }
    // the host's count of its units in, fewer than two (a hazard fit's
    // subjects), which reads every row in their place
    replacement.tooFewUnitsIn =
      !Rf_isNull(tooFewUnitsExpr) && Rf_asLogical(tooFewUnitsExpr) == TRUE;

    // COPY-ON-SET at the one conduit that MOVES the counts: every buffer is
    // sized to the new counts, the ones a null replacement leaves uncopied
    // included, so none is left the old n wide for a later set to fill. They
    // are the closure's until the engine has taken the replacement and moved
    // into the holder after, a move keeping each buffer and so the pointers
    // the engine was handed: the engine refuses a derivation before it
    // installs anything, and the buffers the sampler borrows until then must
    // not move under it.
    // A multinomial sampler's response is its counts, borrowed from the
    // closure's buffers, as are its category offsets, each left empty where
    // the data carry none; it holds no y.
    if (!ownsCounts) ownedResponse.resize(data.numObservations);
    ownedWeights.resize(data.numObservations);
    ownedOffset.resize(data.numObservations);
    ownedTestOffset.resize(data.numTestObservations);
    const double* y = ownsCounts
      ? NULL : adoptVector(ownedResponse, data.y, data.numObservations);
    const double* weights =
      adoptVector(ownedWeights, data.weights, data.numObservations);
    const double* offset =
      adoptVector(ownedOffset, data.offset, data.numObservations);
    const double* testOffset =
      adoptVector(ownedTestOffset, data.testOffset, data.numTestObservations);
    if (newTrials != NULL) {
      ownedBinomialTrials.resize(data.numObservations);
      replacement.trials =
        adoptVector(ownedBinomialTrials, newTrials, data.numObservations);
    }
    bartcore::CategoryCounts categoryCounts{
      counts.data(), countTrials.data(),
      categoryOffset.empty() ? NULL : categoryOffset.data(),
      categoryTestOffset.empty() ? NULL : categoryTestOffset.data()};
    if (ownsCounts) replacement.categoryCounts = &categoryCounts;
    // the loop above bounds every factor cell on both sides against the same
    // fixed level table the engine re-tests, so this refusal is the backstop
    // a header-only host meets rather than a live arm here
    // a refusal comes before anything moves; any other failure, an
    // allocation, can leave the chains part-swapped onto the closure's
    // buffers, so the sampler is released, and the R object re-creates it
    // from its stored state as after a reload
    bool installed = false;
    try {
      installed = sampler.setData(data.predictors.denseValues, y,
                                  data.numObservations, weights, offset,
                                  data.testPredictors.denseValues,
                                  data.numTestObservations, testOffset,
                                  replacement);
    } catch (const bartcore::LeafStandardizationError& error) {
      refused = error;
    } catch (const std::exception& error) {
      failure = error.what();
      holder.sampler.reset();
    } catch (...) {
      failure = "unknown C++ exception";
      holder.sampler.reset();
    }
    // worded once the handler is left, as the wording reads the data object
    if (refused)
      throw std::runtime_error(bartcore_bridge::leafStandardizationMessage(
        dataExpr, *refused, refused->column,
        shape.leafModel == bartcore::LeafModelKind::gp,
        bartcore_bridge::LeafRefusalDoor::setData,
        bartcore_bridge::leafConstantsSource(
          replacement.standardization == bartcore::DerivedValueChoice::supply,
          data.suppliedLeafCenters, refused->covariate,
          !bartcore_bridge::holdsSavedGPDraws(shape))));
    if (!failure.empty())
      Rf_error("$setData failed part-way (%s), so the sampler was released; "
               "its next use re-creates it from its stored state, as after a "
               "reload", failure.c_str());
    if (!installed) Rf_error("a predictor value is not an existing level code");
    holder.ownedResponse = std::move(ownedResponse);
    holder.ownedWeights = std::move(ownedWeights);
    holder.ownedOffset = std::move(ownedOffset);
    holder.ownedTestOffset = std::move(ownedTestOffset);
    if (newTrials != NULL)
      holder.ownedBinomialTrials = std::move(ownedBinomialTrials);
    if (ownsCounts) {
      holder.ownedCounts = std::move(counts);
      holder.ownedTrials = std::move(countTrials);
      holder.ownedCategoryOffset = std::move(categoryOffset);
      holder.ownedCategoryTestOffset = std::move(categoryTestOffset);
    }
    // a family whose augmentation is STATED against the counts takes them
    // through the weight conduit as well, so the latents are drawn against the
    // counts now in force rather than left at the deterministic cold start a
    // data swap installs - a null weight vector being unit counts. Without
    // this a sampler created with counts and handed weightless data would
    // carry omega = 1/4 into the next sweep's tree moves. A multinomial
    // coupling took its weights with its counts and holds no latents.
    if (shape.family == bartcore::ResponseFamily::logistic && !ownsCounts)
      sampler.setWeights(weights);

    // nothing to hold: this door refuses a CSC-built sampler and sparse data,
    // and a dense build keeps no pointer into the new data

    return R_NilValue;
  });
}

SEXP bartcore_setTestPredictor(SEXP ptrExpr, SEXP xTestExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  if (Rf_isNull(xTestExpr)) {
    // removal: back to the no-test-data state, both offsets included
    refuseStaleCategoryTestOffset(!holder.ownedCategoryTestOffset.empty(),
                                  "$setTestPredictor");
    holder.sampler->setTestPredictors(NULL, 0);
    holder.sampler->setTestOffset(NULL);
    holder.ownedTestOffset.clear();
    return R_NilValue;
  }
  refuseUndefinedTestFits(*holder.sampler, "$setTestPredictor");
  refuseStaleCategoryTestOffset(!holder.ownedCategoryTestOffset.empty(),
                                "$setTestPredictor");
  if (Rf_inherits(xTestExpr, "dbartsMixedMatrix"))
    // whole-object replacement by a mixed/sparse container: parse against the
    // training cut grid, then rebuild the typed test store. Both the parse and
    // the leaf-covariate refusal precede any store change, so a rejected
    // container leaves the sampler in its prior state. The parsed sources own
    // buffers, so the unwind-protected scope frees them on the error jump.
    return unwindProtect([&, parsed = ParsedTestContainer{}]() mutable -> SEXP {
      parseTestContainer(parsed, xTestExpr, shape.numPredictors,
                         holder.sampler->data().types.data());
      validateTestContainerAgainstStore(holder.sampler->data(), parsed.view);
      if (holder.sampler->data().testOffset != NULL &&
          parsed.view.numRows != shape.numTestObservations)
        Rf_error("test offset length would no longer match; set the predictors "
                 "and offset together");
      if (!installTestContainer(*holder.sampler, parsed))
        Rf_error("a leaf covariate column cannot be a sparse test column; "
                 "supply it as a dense test column");
      return R_NilValue;
    });
  SEXP dims = Rf_getAttrib(xTestExpr, R_DimSymbol);
  if (Rf_isNull(dims) || Rf_xlength(dims) != 2 ||
      static_cast<size_t>(INTEGER(dims)[1]) != shape.numPredictors)
    Rf_error("$setTestPredictor: requires a matrix with matching columns");
  size_t numTestObservations = static_cast<size_t>(INTEGER(dims)[0]);
  if (holder.sampler->data().testOffset != NULL &&
      numTestObservations != shape.numTestObservations)
    Rf_error("test offset length would no longer match; set the predictors "
             "and offset together");
  for (size_t j = 0; j < shape.numPredictors; ++j)
    validateColumnValues(holder.sampler->data(), j,
                         REAL(xTestExpr) + j * numTestObservations,
                         numTestObservations);
  // buildTest copies the test values into owned storage, so nothing is pinned
  holder.sampler->setTestPredictors(REAL(xTestExpr), numTestObservations);
  // the standing offset survives a same-count rebuild (the refusal above is
  // what holds the two lengths together), so the buffer follows the rows
  holder.ownedTestOffset.resize(numTestObservations);
  return R_NilValue;
}

// offsetExpr may be null (clear); length must match the current test data.
SEXP bartcore_setTestOffset(SEXP ptrExpr, SEXP offsetExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  if (Rf_isNull(offsetExpr)) {
    holder.sampler->setTestOffset(NULL);
    return R_NilValue;
  }
  refuseUndefinedTestFits(*holder.sampler, "$setOffset/$setTestOffset");
  refuseMultiForestTestOffset(*holder.sampler, "$setOffset/$setTestOffset");
  size_t numTestObservations = holder.sampler->shape().numTestObservations;
  if (numTestObservations == 0)
    Rf_error("cannot set a test offset without test predictors");
  if (!Rf_isReal(offsetExpr) ||
      static_cast<size_t>(Rf_xlength(offsetExpr)) != numTestObservations)
    Rf_error("length of test offset must equal number of test observations");
  holder.sampler->setTestOffset(
    adoptVector(holder.ownedTestOffset, REAL(offsetExpr), numTestObservations));
  return R_NilValue;
}

// The combined form the row count may change through; offsetExpr null
// clears the offset alongside the new predictors. A null test matrix
// removes the test data (its offset must be null as well).
SEXP bartcore_setTestPredictorAndOffset(SEXP ptrExpr, SEXP xTestExpr,
                                        SEXP offsetExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  size_t numPredictors = holder.sampler->shape().numPredictors;
  if (Rf_isNull(xTestExpr)) {
    if (!Rf_isNull(offsetExpr))
      Rf_error("when test matrix is NULL, test offset must be as well");
    refuseStaleCategoryTestOffset(!holder.ownedCategoryTestOffset.empty(),
                                  "$setTestPredictorAndOffset");
    holder.sampler->setTestPredictors(NULL, 0);
    holder.sampler->setTestOffset(NULL);
    holder.ownedTestOffset.clear();
    return R_NilValue;
  }
  refuseUndefinedTestFits(*holder.sampler,
                          "$setTestPredictorAndOffset");
  refuseStaleCategoryTestOffset(!holder.ownedCategoryTestOffset.empty(),
                                "$setTestPredictorAndOffset");
  if (!Rf_isNull(offsetExpr))
    refuseMultiForestTestOffset(*holder.sampler,
                                "$setTestPredictorAndOffset");
  if (Rf_inherits(xTestExpr, "dbartsMixedMatrix"))
    // whole-object container replacement plus its offset; parse and the
    // leaf-covariate refusal precede the store change, so a rejected container
    // leaves the sampler untouched
    return unwindProtect([&, parsed = ParsedTestContainer{}]() mutable -> SEXP {
      parseTestContainer(parsed, xTestExpr, numPredictors,
                         holder.sampler->data().types.data());
      validateTestContainerAgainstStore(holder.sampler->data(), parsed.view);
      if (!Rf_isNull(offsetExpr) &&
          (!Rf_isReal(offsetExpr) ||
           static_cast<size_t>(Rf_xlength(offsetExpr)) != parsed.view.numRows))
        Rf_error("length of test offset must equal number of rows in test "
                 "matrix");
      if (!installTestContainer(*holder.sampler, parsed))
        Rf_error("a leaf covariate column cannot be a sparse test column; "
                 "supply it as a dense test column");
      holder.sampler->setTestOffset(adoptVector(
        holder.ownedTestOffset,
        Rf_isNull(offsetExpr) ? NULL : REAL(offsetExpr), parsed.view.numRows));
      return R_NilValue;
    });
  SEXP dims = Rf_getAttrib(xTestExpr, R_DimSymbol);
  if (Rf_isNull(dims) || Rf_xlength(dims) != 2 ||
      static_cast<size_t>(INTEGER(dims)[1]) != numPredictors)
    Rf_error("$setTestPredictorAndOffset: requires a matrix with "
             "matching columns");
  size_t numTestObservations = static_cast<size_t>(INTEGER(dims)[0]);
  if (!Rf_isNull(offsetExpr) &&
      (!Rf_isReal(offsetExpr) ||
       static_cast<size_t>(Rf_xlength(offsetExpr)) != numTestObservations))
    Rf_error("length of test offset must equal number of rows in test matrix");
  for (size_t j = 0; j < numPredictors; ++j)
    validateColumnValues(holder.sampler->data(), j,
                         REAL(xTestExpr) + j * numTestObservations,
                         numTestObservations);

  // buildTest owns the test values; only the borrowed test offset is pinned
  holder.sampler->setTestPredictors(REAL(xTestExpr), numTestObservations);
  holder.sampler->setTestOffset(adoptVector(
    holder.ownedTestOffset, Rf_isNull(offsetExpr) ? NULL : REAL(offsetExpr),
    numTestObservations));
  return R_NilValue;
}

// Case weights: a copy into the holder's own buffer with nothing rescaled and
// nothing drawn; for logistic a model change, the counts being the
// Polya-Gamma shape the next sweep draws the latents under.
// refuseBinaryWeightChange refuses the families whose likelihood has no weight
// slot at all. updateScale re-derives the response transform, and
// updateStandardization the leaf covariate standardization, over the rows the
// weights leave in, after the install; every refusal comes before it.
// tooFewUnitsExpr is as bartcore_setActiveRows's. The answer is
// rederiveAfterInstall's.
SEXP bartcore_setWeights(SEXP ptrExpr, SEXP weightsExpr,
                         SEXP updateScaleExpr,
                         SEXP updateStandardizationExpr,
                         SEXP tooFewUnitsExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  size_t numObservations = shape.numObservations;
  int updateScale = Rf_asLogical(updateScaleExpr);
  bool updateStandardization = Rf_asLogical(updateStandardizationExpr) == TRUE;
  bool tooFewUnits =
    !Rf_isNull(tooFewUnitsExpr) && Rf_asLogical(tooFewUnitsExpr) == TRUE;
  refuseRowsRederivation(*holder.sampler, "$setWeights",
                         ResponseConduit::weights, updateScale,
                         updateStandardization);
  refuseBinaryWeightChange(*holder.sampler);
  if (!Rf_isReal(weightsExpr) ||
      static_cast<size_t>(Rf_xlength(weightsExpr)) != numObservations)
    Rf_error("length of weights must equal number of observations");
  const double* weights = REAL(weightsExpr);
  // the same values creation accepts, or the swap walks the sampler off its
  // family's weight policy: a negative or infinite logistic count has no
  // Polya-Gamma shape. A multinomial sampler reports the logistic family and
  // holds its own rule.
  if (shape.supportsCountsMutation) {
    bartcore_bridge::enforceMultinomialWeightPolicy(
      weights, numObservations, holder.ownedTrials.data(), "$setWeights");
  } else {
    enforceBinaryWeightPolicy(shape.family, weights, numObservations,
                              "$setWeights");
    if (shape.holdsTrials)
      bartcore_bridge::refuseWeightedTrialsOverCap(
        "$setWeights", weights, holder.ownedBinomialTrials.data(),
        numObservations);
    if (shape.family == bartcore::ResponseFamily::nbinom)
      bartcore_bridge::refuseWeightedCountsOverCap(
        "$setWeights", weights, holder.ownedResponse.data(), numObservations,
        holder.sampler->shapeParameter(0), shape.drawsShape);
  }
  // all ones is no weights where the data conduits hand the engine none
  const bool asNone =
    dropsUnitWeights(shape) && allOnes(weights, numObservations);
  holder.sampler->setWeights(
    adoptVector(holder.ownedWeights, asNone ? NULL : weights, numObservations));
  return rederiveAfterInstall(holder, "$setWeights", updateScale,
                              updateStandardization, tooFewUnits);
}

// Between-run reconfiguration. The R side refuses changes to the engine, rng,
// and cut settings; chain and tree counts shape live storage, so they are
// re-checked here.
SEXP bartcore_setControl(SEXP ptrExpr, SEXP controlExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerBase& sampler(*holder.sampler);
  bartcore::SamplerShape shape = sampler.shape();

  if (!Rf_inherits(controlExpr, "dbartsControl"))
    Rf_error("'control' argument to $setControl not of class "
             "'dbartsControl'");

  ParsedControl control;
  parseControl(control, controlExpr);

  if (control.numChains != shape.numChains)
    Rf_error("the bartcore engine cannot change the number of chains of an "
             "existing sampler");

  // the store resize allocates, and fails as an R error with the store and
  // its draws as they were; it goes first so a refusal changes nothing else
  bartcore_bridge::CapturedError storageError;
  captureExceptions(storageError, [&]() {
    sampler.setTreeStorage(control.keepTrees, control.defaultNumSamples);
  });
  if (storageError.failed)
    Rf_error("$setControl: saved-tree storage for %lu samples cannot be "
             "allocated (%s)",
             static_cast<unsigned long>(control.defaultNumSamples),
             storageError.message);
  holder.keepTrainingFits = control.keepTrainingFits;
  sampler.setNumThreads(control.numThreads);
  sampler.setNumThin(control.treeThinningRate);
  sampler.setVerbose(control.verbose, control.printEvery);
  sampler.setRescaleTrees(control.rescaleTrees);
  sampler.setFreshLatentsAfterChange(control.freshLatentsAfterChange);

  return R_NilValue;
}

} // extern "C"

namespace {

/// Writes the residual prior half of \p model into \p parameters: gaussian
/// and aft both draw sigma from a variance prior; the binary families fix it,
/// so a model install leaves their sigma alone.
void fillResidualParameters(bartcore::ModelParameters& parameters,
                            const ParsedModel& model, SEXP dataExpr,
                            const bartcore::SamplerShape& shape) {
  bool drawsSigma = shape.family == bartcore::ResponseFamily::gaussian ||
                    shape.family == bartcore::ResponseFamily::aft;
  if (!drawsSigma) return;
  // the prior half travels in both arms: a homoscedastic chain reads it only
  // when sigma is drawn, but a heteroscedastic one recalibrates its scale leaf
  // from the whole triple whatever fixed() says about sigma
  parameters.sigmaDf = model.sigmaDf;
  parameters.sigmaRawScale = model.sigmaRawScale;
  if (model.sigmaIsFixed) {
    // documented semantics: fixed(value) holds the residual variance
    parameters.sigmaIsFixed = true;
    parameters.sigmaEstimate = std::sqrt(model.fixedSigmaSq);
  } else {
    parameters.sigmaEstimate = rc_getDouble(
      Rf_getAttrib(dataExpr, Rf_install("sigma")), "sigma estimate",
      RC_LENGTH | RC_EQ, rc_asRLength(1), RC_NA | RC_YES, RC_VALUE | RC_GT,
      0.0, RC_END);
  }
}

/// The fitting function's leaf prior \p model states, for the engine.
bartcore::FittingLeafPrior fittingLeafPriorOf(const ParsedModel& model) {
  bartcore::FittingLeafPrior prior;
  prior.k = model.k;
  prior.updateK = model.updateK;
  prior.kHyperprior.degreesOfFreedom = model.kDf;
  prior.kHyperprior.scale = model.kScale;
  prior.namedSd = model.namedSd;
  return prior;
}

/// Whether \p sampler has forests the fitting function's leaf prior reaches,
/// as installFittingLeafPrior writes them: a multinomial sampler's category
/// forests always, an amplitude sampler's where the engine has a forest for
/// it. Writes nothing.
bool takesFittingLeafPrior(const bartcore::SamplerBase& sampler,
                           const ParsedModel& model) {
  if (sampler.shape().supportsCountsMutation)
    return !model.updateK && !std::isfinite(model.namedSd) && model.k > 0.0;
  return true;
}

/// Installs the fitting function's leaf prior \p model states on every
/// forest it reaches: a held k on every category forest of a multinomial
/// sampler, leaving the softmax map's scale; on an amplitude sampler the
/// forests with no basis it reaches (Sampler::setFittingLeafPrior). The one
/// writer behind $setLeafPrior and $setModel on samplers of several forests.
/// False, writing nothing, where no forest takes it.
bool installFittingLeafPrior(bartcore::SamplerBase& sampler,
                             const ParsedModel& model) {
  bartcore::SamplerShape shape = sampler.shape();
  if (shape.supportsCountsMutation) {
    if (!takesFittingLeafPrior(sampler, model)) return false;
    for (std::size_t f = 0; f < shape.numForests; ++f)
      if (!sampler.setForestFixedK(f, model.k)) return false;
    return true;
  }
  return sampler.setFittingLeafPrior(fittingLeafPriorOf(model));
}

} // namespace

extern "C" {

/// Prior replacement; installing a model before any run matches creating
/// with it.
SEXP bartcore_setModel(SEXP ptrExpr, SEXP modelExpr, SEXP dataExpr,
                       SEXP controlExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerBase& sampler(*holder.sampler);
  bartcore::SamplerShape shape = sampler.shape();
  refuseMultiForestMutation(sampler, "$setModel");

  if (!Rf_inherits(modelExpr, "dbartsModel"))
    Rf_error("'model' argument to $setModel not of class "
             "'dbartsModel'");
  if (!Rf_inherits(controlExpr, "dbartsControl"))
    Rf_error("'control' argument to $setModel not of class "
             "'dbartsControl'");

  return unwindProtect([&, model = ParsedModel{}, moveRecord = MoveRecord{},
                        moveForests = std::vector<bartcore::MoveSettings>{},
                        moveVariance = bartcore::MoveSettings{},
                        refusal = std::string{},
                        dart = bartcore::DartPrior{}]() mutable -> SEXP {
    parseModel(model, modelExpr, shape.numPredictors);
    // the variance forest recalibrates to the new residual prior; its tree
    // count is read off the record the R surface keeps on the model
    if (shape.hasVarianceForest) refuseVarianceCalibration(model, modelExpr);
    // the tree count is fixed at creation; the R surface keeps the sampler's
    // records on the model it installs, so this is the backstop for a caller
    // that installs a model of its own
    if (model.numTrees != shape.numTrees)
      Rf_error("the bartcore engine cannot change the number of trees of an "
               "existing sampler");
    parseProposalProbs(model, controlExpr);
    if (proposalMixIsRefused(shape.leafModel, model))
      Rf_error("%s", monotoneProposalMixMessage);
    // the settings in force on every forest after the install, resolved and
    // checked before the engine is touched so that a refusal changes nothing
    parseMoveRecord(moveRecord, controlExpr, modelExpr);
    if (const char* refusal =
          resolveMoveSettings(moveForests, moveVariance, moveRecord, shape))
      Rf_error("%s", refusal);
    if (const char* refusal =
          monotoneModelChangeRefusal(shape, model, shape.numPredictors))
      Rf_error("%s", refusal);

    // the leaf model is a template instantiation: the designation and its
    // kind are fixed at creation, so a replacement prior must carry the same
    bool designationMatches =
      model.leafCovariateColumns.size() == shape.numLeafCovariates &&
      model.gpLeaves == shape.usesFunctionLeaves;
    for (size_t j = 0; designationMatches &&
         j < model.leafCovariateColumns.size(); ++j)
      designationMatches =
        model.leafCovariateColumns[j] == shape.leafCovariateColumns[j];
    if (!designationMatches)
      Rf_error("the leaf covariate designation is fixed when a sampler is "
               "created; make a new sampler instead");

    bartcore::ModelParameters parameters;
    parameters.base = model.base;
    parameters.power = model.power;
    parameters.splitProbabilities = model.splitProbabilities;
    parameters.birthOrDeathProbability = model.birthOrDeathProbability;
    parameters.swapProbability = model.swapProbability;
    parameters.changeProbability = model.changeProbability;
    parameters.perturbProbability = model.perturbProbability;
    parameters.perturbWidth = model.perturbWidth;
    parameters.ruleGibbsProbability = model.ruleGibbsProbability;
    parameters.birthProbability = model.birthProbability;
    parameters.nodeScale = model.nodeScale;
    // carried so the install states the named sd against the transform in
    // force; without it $setModel(sampler$model) - a no-op round trip - would
    // revert to the model's reference k
    parameters.namedSd = model.namedSd;
    parameters.updateK = model.updateK;
    if (parameters.updateK) {
      parameters.kHyperprior.degreesOfFreedom = model.kDf;
      parameters.kHyperprior.scale = model.kScale;
    } else {
      parameters.k = model.k;
    }
    fillResidualParameters(parameters, model, dataExpr, shape);

    // a zero clears its column from the forest's mask, which a live tree
    // splitting on it would contradict; checked over every chain before any
    // is written
    if (parameters.splitProbabilities != NULL && !shape.usesDart) {
      std::int32_t column =
        sampler.liveSplitOnZeroProbability(parameters.splitProbabilities);
      if (column >= 0) {
        refusal = "$setModel cannot give split probability zero to the "
                  "predictor " +
                  bartcore_bridge::predictorColumnLabel(
                    dataExpr, static_cast<size_t>(column)) +
                  ": a live tree splits on it; give it a positive probability "
                  "or make a new sampler instead";
        Rf_error("%s", refusal.c_str());
      }
    }

    // the parameters beyond the prior: a Student-t df, a negative-binomial
    // shape (the model's record, as at creation), DART's settings and a gp
    // lengthscale, each checked here so that the installs after the prior's
    // cannot fail
    bool installsDf = std::isfinite(model.residualDf);
    if (installsDf && !shape.carriesResidualDf)
      Rf_error("$setModel: this sampler has no Student-t degrees of freedom "
               "('resid.df') to change");
    bool installsShape = model.countResponse;
    if (installsShape &&
        (!shape.carriesShape ||
         (model.shape > 0.0 && (model.shape != std::round(model.shape) ||
                                model.shape > bartcore::maximumCount))))
      Rf_error("$setModel: the negative-binomial shape must be a whole number "
               "no larger than %g, on a negative-binomial sampler",
               bartcore::maximumCount);
    if (installsShape)
      bartcore_bridge::refuseWeightedCountsOverCap(
        "$setModel", sampler.weights(), holder.ownedResponse.data(),
        shape.numObservations, model.shape, !(model.shape > 0.0));
    bool installsDart = parseDartSettings(dart, modelExpr);
    if (installsDart != shape.usesDart)
      Rf_error("$setModel cannot change the tree prior's kind");
    // the lengthscale alone can be refused by what the sampler holds, so it
    // goes in before anything else is written
    if (!model.gpLengthscales.empty()) {
      bool heldBySavedDraws = false;
      if (!sampler.setLeafLengthscales(model.gpLengthscales.data(),
                                       model.gpLengthscales.size(),
                                       &heldBySavedDraws))
        Rf_error("%s", heldBySavedDraws
          ? "$setModel cannot change a gp leaf's lengthscale on a sampler "
            "holding kept draws, which replay only under the kernel they were "
            "drawn with; make a new sampler instead"
          : "$setModel: the gp leaf's lengthscales do not fit this sampler");
    }

    // split probabilities are copied per chain before the model goes away
    sampler.setModel(parameters);
    // setModel wrote the control's mixture and width; a forest stating its
    // own takes it back, and every forest the control's mode or its own.
    // Without a record this writes what setModel just wrote
    installMoveSettings(sampler, moveForests, moveVariance);
    // everything above was checked, so a refusal here is a broken check and
    // must not pass as a taken call with the sampler half written
    if ((installsDf && !sampler.setResidualDf(model.residualDf)) ||
        (installsShape && !sampler.setNegativeBinomialShape(model.shape)) ||
        (installsDart && !sampler.setDart(dart)))
      Rf_error("$setModel: an install the checks passed was refused");

    return R_NilValue;
  });
}

/// $setModel on a sampler of several forests or a multinomial one, which
/// never takes the single forest's install: its leaf-scale write would
/// discard a sharer's share and a calibrated scale. The residual prior, each
/// mean forest's depth from \p basesExpr and \p powersExpr, one per forest,
/// the move settings and, where \p leafPriorExpr is TRUE, the fitting
/// function's leaf prior (installFittingLeafPrior). Every check comes before
/// the first write, so a refusal changes nothing.
SEXP bartcore_setModelForests(SEXP ptrExpr, SEXP modelExpr, SEXP dataExpr,
                              SEXP controlExpr, SEXP basesExpr,
                              SEXP powersExpr, SEXP leafPriorExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerBase& sampler(*holder.sampler);
  bartcore::SamplerShape shape = sampler.shape();
  if (!bartcore_bridge::isMultiForest(sampler))
    Rf_error("$setModel: this route is for a sampler of several forests");
  if (!Rf_inherits(modelExpr, "dbartsModel"))
    Rf_error("'model' argument to $setModel not of class 'dbartsModel'");
  if (!Rf_inherits(controlExpr, "dbartsControl"))
    Rf_error("'control' argument to $setModel not of class "
             "'dbartsControl'");
  if (!Rf_isReal(basesExpr) || !Rf_isReal(powersExpr) ||
      static_cast<std::size_t>(Rf_xlength(basesExpr)) != shape.numForests ||
      static_cast<std::size_t>(Rf_xlength(powersExpr)) != shape.numForests)
    Rf_error("$setModel: one base and one power for each forest");
  bool installsLeafPrior = Rf_asLogical(leafPriorExpr) == TRUE;
  const double* bases = REAL(basesExpr);
  const double* powers = REAL(powersExpr);
  for (std::size_t f = 0; f < shape.numForests; ++f) {
    if (!(bases[f] > 0.0 && bases[f] < 1.0))
      Rf_error("tree prior base must be in (0, 1)");
    if (!(powers[f] > 0.0)) Rf_error("tree prior power must be positive");
  }

  return unwindProtect([&, model = ParsedModel{}, moveRecord = MoveRecord{},
                        moveForests = std::vector<bartcore::MoveSettings>{},
                        moveVariance = bartcore::MoveSettings{}]() mutable
                       -> SEXP {
    parseModel(model, modelExpr, shape.numPredictors);
    parseMoveRecord(moveRecord, controlExpr, modelExpr);
    if (const char* refusal =
          resolveMoveSettings(moveForests, moveVariance, moveRecord, shape))
      Rf_error("%s", refusal);
    bartcore::ModelParameters parameters;
    fillResidualParameters(parameters, model, dataExpr, shape);
    if (installsLeafPrior && !takesFittingLeafPrior(sampler, model))
      Rf_error("$setModel: no forest of this sampler takes the fitting "
               "function's leaf prior");

    // the leaf prior alone can be refused by what the chains hold, so it
    // goes in first
    if (installsLeafPrior && !installFittingLeafPrior(sampler, model))
      Rf_error("$setModel: no forest of this sampler takes the fitting "
               "function's leaf prior");
    for (std::size_t f = 0; f < shape.numForests; ++f)
      if (!sampler.setForestTreePrior(f, bases[f], powers[f]))
        Rf_error("$setModel: an install the checks passed was refused");
    sampler.setResidualPrior(parameters);
    installMoveSettings(sampler, moveForests, moveVariance);
    return R_NilValue;
  });
}

/// The fitting function's leaf prior \p modelExpr states, alone, on a sampler
/// of several forests or a multinomial one (installFittingLeafPrior): the
/// write behind $setLeafPrior there. False-free: a refusal is an error and
/// writes nothing.
SEXP bartcore_setFittingLeafPrior(SEXP ptrExpr, SEXP modelExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerBase& sampler(*holder.sampler);
  bartcore::SamplerShape shape = sampler.shape();
  if (!bartcore_bridge::isMultiForest(sampler))
    Rf_error("the fitting function's leaf prior is written this way only on "
             "a sampler of several forests");
  if (!Rf_inherits(modelExpr, "dbartsModel"))
    Rf_error("'model' argument not of class 'dbartsModel'");
  return unwindProtect([&, model = ParsedModel{}]() mutable -> SEXP {
    parseModel(model, modelExpr, shape.numPredictors);
    if (!installFittingLeafPrior(sampler, model))
      Rf_error("no forest of this sampler takes the fitting function's leaf "
               "prior");
    return R_NilValue;
  });
}

/// The move settings alone: every forest stating none of its own takes the
/// control's mixture, perturb window and level-step mode, and a forest's own
/// stays. No prior is installed and nothing else moves. Resolved and checked
/// in full before any chain is written, so a refusal changes nothing.
SEXP bartcore_setMoveSettings(SEXP ptrExpr, SEXP controlExpr,
                              SEXP modelExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerBase& sampler(*holder.sampler);
  if (!Rf_inherits(controlExpr, "dbartsControl"))
    Rf_error("'control' argument to $setControl not of class "
             "'dbartsControl'");
  if (!Rf_inherits(modelExpr, "dbartsModel"))
    Rf_error("'model' argument to $setControl not of class 'dbartsModel'");
  return unwindProtect([&, moveRecord = MoveRecord{},
                        moveForests = std::vector<bartcore::MoveSettings>{},
                        moveVariance =
                          bartcore::MoveSettings{}]() mutable -> SEXP {
    parseMoveRecord(moveRecord, controlExpr, modelExpr);
    if (const char* refusal = resolveMoveSettings(
          moveForests, moveVariance, moveRecord, sampler.shape()))
      Rf_error("%s", refusal);
    installMoveSettings(sampler, moveForests, moveVariance);
    return R_NilValue;
  });
}

SEXP bartcore_isValidPointer(SEXP ptrExpr) {
  // two ways to be dead: a pointer that never carried a holder (a
  // deserialized one, whose address does not survive), and a holder whose
  // engine dbarts_sampler_destroy released early. Both route the R5 object to
  // the same re-creation branch.
  BartcoreHolder* holder =
    static_cast<BartcoreHolder*>(R_ExternalPtrAddr(ptrExpr));
  return Rf_ScalarLogical(
    holder != NULL && holder->sampler != NULL ? TRUE : FALSE);
}

// What the flat entries have set since the R object's data last copied it in,
// as the sampler holds it now: a list of the response, the offset, or both, or
// NULL where nothing is marked, the answer to nearly every read of those data.
// The response is the holder's own buffer, on the scale and in the codes
// $setResponse writes; the offset is the sampler-wide one, never a chain's own,
// and a removed one an entry of NULL. The marks stand until
// bartcore_clearFlatSets, once the data hold the values. A sampler with no live
// engine has none to give, and neither has an object still being made, whose
// field holds no pointer.
SEXP bartcore_flatSets(SEXP ptrExpr) {
  const BartcoreHolder* holder = TYPEOF(ptrExpr) != EXTPTRSXP ? NULL
    : static_cast<const BartcoreHolder*>(R_ExternalPtrAddr(ptrExpr));
  if (holder == NULL || holder->sampler == NULL) return R_NilValue;
  const bartcore_bridge::FlatSets marked = holder->flatSets;

  const char* names[] = {"", "", ""};
  const double* values[2];
  int numSets = 0;
  if (marked.response) {
    names[numSets] = "response";
    values[numSets++] = holder->ownedResponse.data();
  }
  if (marked.offset) {
    names[numSets] = "offset";
    values[numSets++] = holder->sampler->offset();
  }
  if (numSets == 0) return R_NilValue;

  const size_t numObservations = holder->sampler->shape().numObservations;
  SEXP resultExpr = PROTECT(Rf_mkNamed(VECSXP, names));
  for (int k = 0; k < numSets; ++k) {
    if (values[k] == NULL) continue;
    SEXP valuesExpr =
      Rf_allocVector(REALSXP, static_cast<R_xlen_t>(numObservations));
    SET_VECTOR_ELT(resultExpr, k, valuesExpr);
    std::memcpy(REAL(valuesExpr), values[k],
                numObservations * sizeof(double));
  }
  UNPROTECT(1);
  return resultExpr;
}

SEXP bartcore_clearFlatSets(SEXP ptrExpr) {
  bartcore_bridge::FlatSets& marked = holderFromExpression(ptrExpr).flatSets;
  marked.response = marked.offset = false;
  return R_NilValue;
}

// The sigma dbarts_sampler_setSigma was last handed, until
// bartcore_clearFlatSigma, or NULL where the R object's model owes none; the
// same samplers as in bartcore_flatSets have none to give.
SEXP bartcore_flatSigma(SEXP ptrExpr) {
  const BartcoreHolder* holder = TYPEOF(ptrExpr) != EXTPTRSXP ? NULL
    : static_cast<const BartcoreHolder*>(R_ExternalPtrAddr(ptrExpr));
  if (holder == NULL || holder->sampler == NULL ||
      holder->flatSets.sigma == 0.0)
    return R_NilValue;
  return Rf_ScalarReal(holder->flatSets.sigma);
}

SEXP bartcore_clearFlatSigma(SEXP ptrExpr) {
  holderFromExpression(ptrExpr).flatSets.sigma = 0.0;
  return R_NilValue;
}

SEXP bartcore_getSigmas(SEXP ptrExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  size_t numChains = holder.sampler->shape().numChains;
  SEXP result =
    PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(numChains)));
  for (size_t c = 0; c < numChains; ++c)
    REAL(result)[c] = holder.sampler->sigma(c);
  UNPROTECT(1);
  return result;
}

// How each chain's Polya-Gamma latents were drawn since it started: a
// chains-by-four matrix of the rows stepped, drawn by one rejection draw of
// the whole shape, split with a fraction, and kept on a close call; NULL for
// a family without such latents.
SEXP bartcore_getLatentStepCounts(SEXP ptrExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  if (!shape.holdsPolyaGammaLatents) return R_NilValue;
  size_t numChains = shape.numChains;
  SEXP result = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(numChains), 4));
  double* counts = REAL(result);
  for (size_t c = 0; c < numChains; ++c) {
    bartcore::LatentStepCounts chain = holder.sampler->latentStepCounts(c);
    counts[c] = static_cast<double>(chain.steps);
    counts[c + numChains] = static_cast<double>(chain.rejections);
    counts[c + 2 * numChains] = static_cast<double>(chain.rejectionSplits);
    counts[c + 3 * numChains] = static_cast<double>(chain.closeCalls);
  }
  SEXP columnNames = PROTECT(Rf_allocVector(STRSXP, 4));
  SET_STRING_ELT(columnNames, 0, Rf_mkChar("steps"));
  SET_STRING_ELT(columnNames, 1, Rf_mkChar("rejections"));
  SET_STRING_ELT(columnNames, 2, Rf_mkChar("rejection.splits"));
  SET_STRING_ELT(columnNames, 3, Rf_mkChar("close.calls"));
  SEXP dimNames = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(dimNames, 1, columnNames);
  Rf_setAttrib(result, R_DimNamesSymbol, dimNames);
  UNPROTECT(3);
  return result;
}

// Forces the method the Polya-Gamma latents are drawn by, an index into
// bartcore::LatentMethod (rule, step, rejection, split) the R side checks.
SEXP bartcore_setLatentMethod(SEXP ptrExpr, SEXP methodExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  holder.sampler->setLatentMethod(
    static_cast<bartcore::LatentMethod>(Rf_asInteger(methodExpr)));
  return R_NilValue;
}

// The Polya-Gamma draws' test-only settings: the widening of every enclosure
// they decide on, the scale on the shape the rule's step region reads and the
// chance a step keeps its row without proposing.
SEXP bartcore_setLatentTestSettings(SEXP ptrExpr, SEXP widenExpr,
                                    SEXP regionScaleExpr, SEXP stepKeepExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::LatentTestSettings settings;
  settings.widen = Rf_asReal(widenExpr);
  settings.regionScale = Rf_asReal(regionScaleExpr);
  settings.stepKeep = Rf_asReal(stepKeepExpr);
  holder.sampler->setLatentTestSettings(settings);
  return R_NilValue;
}

// The shape r in force on each chain - the mid-sweep read of the scalar
// the recorded shape channel stores once per kept draw, without
// serializing state. NULL, rather than a filler value, off a family that
// carries no shape: the caller then tests for the channel instead of
// comparing against a number that would mean nothing.
SEXP bartcore_getShape(SEXP ptrExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerShape shape = holder.sampler->shape();
  if (!shape.carriesShape) return R_NilValue;
  size_t numChains = shape.numChains;
  SEXP result =
    PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(numChains)));
  for (size_t c = 0; c < numChains; ++c)
    REAL(result)[c] = holder.sampler->shapeParameter(c);
  UNPROTECT(1);
  return result;
}

SEXP bartcore_getSumsOfSquaredResiduals(SEXP ptrExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  size_t numChains = holder.sampler->shape().numChains;
  SEXP result =
    PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(numChains)));
  for (size_t c = 0; c < numChains; ++c)
    REAL(result)[c] = holder.sampler->sumOfSquaredResiduals(c);
  UNPROTECT(1);
  return result;
}

// Predictor mutation. The sampler borrows a full replacement matrix
// (R/bartcore.R retains it on success); column and per-observation updates
// write in place into the matrix the sampler currently borrows, so they
// alias the R-side data.

// What a predictor update does to cut grids and the splits on them, as the R
// methods hand it over: 0 keeps every grid, 1 re-derives the grids and keeps
// each split's position, 2 re-derives them and moves each split by value.
// setCutPoints takes 1 or 2 for the grid it is given. R resolves the word, so
// any other value is a caller that is not the package.
static int splitRuleFromExpression(SEXP ruleExpr, const char* method,
                                   bool allowNone) {
  int rule = Rf_isInteger(ruleExpr) && Rf_xlength(ruleExpr) == 1
    ? INTEGER(ruleExpr)[0] : NA_INTEGER;
  if (rule == NA_INTEGER || rule < (allowNone ? 0 : 1) || rule > 2)
    Rf_error("%s: unrecognized rule for cut points and splits", method);
  return rule;
}
static bartcore::SplitPlacement splitPlacementFromRule(int rule) {
  return rule == 2 ? bartcore::SplitPlacement::byValue
                   : bartcore::SplitPlacement::byPosition;
}

// A numeric column's grid is derived from whatever values it is given, so the
// one refusal left to a predictor update is a factor value off its level
// table; validateSourceColumnValues names the cell first for every caller
// here, and this holds the engine's own check.
static const char* const predictorLevelRefusal =
  "$setPredictor: a factor column was given a value that is not one of its "
  "levels";

// A predictor update's answer: whether it went in, carrying, where the
// re-derivation kept a covariate's numbers for want of two values over the
// rows in, "standardization.kept", the kept covariates' positions from 1, and
// "warn", firstKeep's answer, both for R to read and strip.
static SEXP predictorUpdateAnswer(BartcoreHolder& holder, bool accepted,
                                  const std::vector<std::uint8_t>& kept) {
  SEXP resultExpr = keptCovariatesAnswer(accepted, kept);
  if (resultExpr == R_NilValue)
    return Rf_ScalarLogical(accepted ? TRUE : FALSE);
  PROTECT(resultExpr);
  setAttribByName(resultExpr, "warn",
                  Rf_ScalarLogical(firstKeep(holder, true) ? TRUE : FALSE));
  UNPROTECT(1);
  return resultExpr;
}

// A predictor update's tooFewUnitsExpr, TRUE or NULL: the host counted fewer
// than two of its units in (a hazard fit's subjects), which keeps every
// replaced covariate's numbers (Sampler::rederiveStandardization).
static bool tooFewUnitsFromExpression(SEXP tooFewUnitsExpr) {
  return !Rf_isNull(tooFewUnitsExpr) && Rf_asLogical(tooFewUnitsExpr) == TRUE;
}

// A predictor update's updateStandardization: TRUE derives the leaf
// covariate standardization again over the values the update leaves at the
// rows in the likelihood, after an update that went in, which a gp sampler
// holding saved draws refuses before anything moves
// (refuseSavedGPStandardizationUpdate).
static bool standardizationUpdateFromExpression(
    const bartcore::SamplerBase& sampler, SEXP updateExpr) {
  bool update = Rf_asLogical(updateExpr) == TRUE;
  refuseSavedGPStandardizationUpdate(sampler, "$setPredictor", update);
  return update;
}

SEXP bartcore_setPredictor(SEXP ptrExpr, SEXP dataExpr, SEXP xExpr,
                           SEXP forceUpdateExpr, SEXP updateCutPointsExpr,
                           SEXP updateStandardizationExpr,
                           SEXP tooFewUnitsExpr) {
  // the parsed buffers are owned across validateSourceColumnValues, whose
  // refusal longjmps past their destructors
  return unwindProtect(
    [&, parsed = ParsedMutationSource{},
     refused = std::optional<bartcore::LeafStandardizationError>{}]() mutable
    -> SEXP {
    const char* shapeMessage =
      "$setPredictor requires a matrix with matching dimensions";
    BartcoreHolder& holder(holderFromExpression(ptrExpr));
    bartcore::SamplerShape shape = holder.sampler->shape();
    // no shape guard left: the two-phase transaction covers every forest and
    // the variance forest, so an unforced call vetoes or rolls back rather
    // than accepting a change one ensemble would misroute
    refuseMutationOnView(*holder.sampler, "$setPredictor");
    bool updateStandardization = standardizationUpdateFromExpression(
      *holder.sampler, updateStandardizationExpr);
    bartcore::PredictorSource view;
    if (Rf_isReal(xExpr)) {
      SEXP dims = Rf_getAttrib(xExpr, R_DimSymbol);
      if (Rf_isNull(dims) || Rf_xlength(dims) != 2 ||
          static_cast<size_t>(INTEGER(dims)[0]) != shape.numObservations ||
          static_cast<size_t>(INTEGER(dims)[1]) != shape.numPredictors)
        Rf_error("%s", shapeMessage);
      view = bartcore::densePredictorSource(
        REAL(xExpr), shape.numObservations, shape.numPredictors);
    } else {
      if (!parseMutationSource(parsed, xExpr, shape.numObservations,
                               shape.numPredictors, shapeMessage))
        Rf_error("%s", shapeMessage);
      prepareMutationSource(parsed, holder.sampler->data().types.data());
      view = parsed.view;
    }

    for (size_t j = 0; j < shape.numPredictors; ++j)
      validateSourceColumnValues(holder.sampler->data(), j, view, j);

    int rule = splitRuleFromExpression(updateCutPointsExpr, "$setPredictor",
                                       true);
    bartcore::StandardizationUpdate standardization{
      updateStandardization, tooFewUnitsFromExpression(tooFewUnitsExpr)};
    bartcore::PredictorUpdateResult result =
      bartcore_bridge::predictorUpdateOrRefuse(
        holder, dataExpr, refused, [&]() {
          return holder.sampler->setPredictor(
            view, Rf_asLogical(forceUpdateExpr) == TRUE, rule != 0,
            splitPlacementFromRule(rule), standardization);
        });
    if (result == bartcore::PredictorUpdateResult::invalidCutPoints)
      Rf_error("%s", predictorLevelRefusal);
    std::vector<std::uint8_t> kept;
    if (updateStandardization &&
        result == bartcore::PredictorUpdateResult::accepted)
      kept = rederiveOrRelease(holder, "$setPredictor", nullptr,
                               standardization.tooFewUnitsIn);
    // the engine copied the values into owned codes and buffers and keeps no
    // pointer into xExpr; a CSC store now owning every column lets go of its
    // creation slices
    releaseOwnedSlices(ptrExpr, holder.sampler->data());
    return predictorUpdateAnswer(
      holder, result == bartcore::PredictorUpdateResult::accepted, kept);
  });
}

SEXP bartcore_updatePredictor(SEXP ptrExpr, SEXP dataExpr, SEXP xExpr,
                              SEXP columnsExpr, SEXP forceUpdateExpr,
                              SEXP updateCutPointsExpr,
                              SEXP updateStandardizationExpr,
                              SEXP tooFewUnitsExpr) {
  // replaced is live across the re-derivation, which can raise
  return unwindProtect([&, columns = std::vector<size_t>{},
                        parsed = ParsedMutationSource{},
                        replaced = std::vector<std::uint8_t>{},
                        refused = std::optional<
                          bartcore::LeafStandardizationError>{}]() mutable
                       -> SEXP {
    const char* shapeMessage =
      "$setPredictor requires numObservations values per column";
    BartcoreHolder& holder(holderFromExpression(ptrExpr));
    // unguarded, as bartcore_setPredictor above
    refuseMutationOnView(*holder.sampler, "$setPredictor");
    bool updateStandardization = standardizationUpdateFromExpression(
      *holder.sampler, updateStandardizationExpr);
    bartcore::SamplerShape shape = holder.sampler->shape();
    size_t numObservations = shape.numObservations;
    size_t numPredictors = shape.numPredictors;

    size_t numColumns = static_cast<size_t>(Rf_xlength(columnsExpr));
    if (numColumns == 0 ||
        (Rf_isReal(xExpr) && static_cast<size_t>(Rf_xlength(xExpr)) !=
                               numObservations * numColumns))
      Rf_error("%s", shapeMessage);

    columns.resize(numColumns);
    for (size_t k = 0; k < numColumns; ++k) {
      int column = INTEGER(columnsExpr)[k];
      if (column < 1 || static_cast<size_t>(column) > numPredictors)
        Rf_error("$setPredictor: column out of range");
      columns[k] = static_cast<size_t>(column - 1);
    }

    bartcore::PredictorSource view;
    if (Rf_isReal(xExpr)) {
      view = bartcore::densePredictorSource(REAL(xExpr), numObservations,
                                            numColumns);
    } else {
      if (!parseMutationSource(parsed, xExpr, numObservations, numColumns,
                               shapeMessage))
        Rf_error("%s", shapeMessage);
      // the store's type of each column the argument names, in argument order
      parsed.storeTypes.resize(numColumns);
      for (size_t k = 0; k < numColumns; ++k)
        parsed.storeTypes[k] = holder.sampler->data().types[columns[k]];
      prepareMutationSource(parsed, parsed.storeTypes.data());
      view = parsed.view;
    }

    for (size_t k = 0; k < numColumns; ++k)
      validateSourceColumnValues(holder.sampler->data(), columns[k], view, k);

    int rule = splitRuleFromExpression(updateCutPointsExpr, "$setPredictor",
                                       true);
    bartcore::StandardizationUpdate standardization{
      updateStandardization, tooFewUnitsFromExpression(tooFewUnitsExpr)};
    bartcore::PredictorUpdateResult result =
      bartcore_bridge::predictorUpdateOrRefuse(
        holder, dataExpr, refused, [&]() {
          return holder.sampler->updatePredictor(
            view, columns.data(), numColumns,
            Rf_asLogical(forceUpdateExpr) == TRUE, rule != 0,
            splitPlacementFromRule(rule), standardization);
        });
    if (result == bartcore::PredictorUpdateResult::invalidCutPoints)
      Rf_error("%s", predictorLevelRefusal);
    // derived for the replaced columns alone, as their cut points are
    std::vector<std::uint8_t> kept;
    if (updateStandardization &&
        result == bartcore::PredictorUpdateResult::accepted) {
      replaced.assign(numPredictors, 0);
      for (size_t column : columns) replaced[column] = 1;
      kept = rederiveOrRelease(holder, "$setPredictor", replaced.data(),
                               standardization.tooFewUnitsIn);
    }
    releaseOwnedSlices(ptrExpr, holder.sampler->data());
    return predictorUpdateAnswer(
      holder, result == bartcore::PredictorUpdateResult::accepted, kept);
  });
}

SEXP bartcore_setCutPoints(SEXP ptrExpr, SEXP cutPointsExpr,
                           SEXP columnsExpr, SEXP currentPredictorsExpr,
                           SEXP splitsExpr) {
  // the by-value scratch is freed by the wrapper on the Rf_error jump
  return unwindProtect([&, cutPoints = std::vector<const double*>{},
                        numCutPoints = std::vector<std::uint32_t>{},
                        columns = std::vector<size_t>{}]() mutable -> SEXP {
    BartcoreHolder& holder(holderFromExpression(ptrExpr));
    refuseMutationOnView(*holder.sampler, "$setCutPoints");
    bartcore::SplitPlacement placement = splitPlacementFromRule(
      splitRuleFromExpression(splitsExpr, "$setCutPoints", false));
    size_t numPredictors = holder.sampler->shape().numPredictors;
    // dense columns re-quantize from the supplied data@x; CSC/mixed columns
    // read their retained slices, so a non-matrix source is passed as null
    const double* currentPredictors =
      Rf_isReal(currentPredictorsExpr) ? REAL(currentPredictorsExpr) : NULL;

    // a null column argument addresses every column with one entry each, the
    // list a sampler reports; a factor column's entry is skipped unread, of
    // whatever type it is, its grid following its level table
    bool wholeList = Rf_isNull(columnsExpr);
    size_t numEntries = wholeList
      ? numPredictors : static_cast<size_t>(Rf_xlength(columnsExpr));
    if (numEntries == 0 ||
        static_cast<size_t>(Rf_xlength(cutPointsExpr)) != numEntries)
      Rf_error("$setCutPoints: requires one cut point vector per column");

    cutPoints.reserve(numEntries);
    numCutPoints.reserve(numEntries);
    columns.reserve(numEntries);
    for (size_t k = 0; k < numEntries; ++k) {
      size_t column = k;
      if (!wholeList) {
        int named = INTEGER(columnsExpr)[k];
        if (named < 1 || static_cast<size_t>(named) > numPredictors)
          Rf_error("$setCutPoints: column out of range");
        column = static_cast<size_t>(named - 1);
      }
      if (holder.sampler->data().isFactor(column)) {
        if (wholeList) continue;
        // a factor column's grid follows its level table, so an externally
        // chosen one would strand its codes off their own levels
        Rf_error("%s", holder.sampler->data().splitsBySubset(column)
                   ? "cannot set cut points for a categorical predictor"
                   : "cannot set cut points for an ordered factor predictor");
      }

      SEXP cutsExpr = VECTOR_ELT(cutPointsExpr, static_cast<R_xlen_t>(k));
      // the R method refuses an entry that is not numeric first and hands
      // doubles over; this holds the entry for any other caller
      if (!Rf_isReal(cutsExpr))
        Rf_error("$setCutPoints: 'cuts' must be numeric");
      R_xlen_t numCuts = Rf_xlength(cutsExpr);
      // codes must fit xint_t with naCode reserved, so a grid past
      // maxNumCutsRepresentable would pool its top bin with missing values
      if (static_cast<std::uint64_t>(numCuts) >
          bartcore::maxNumCutsRepresentable)
        Rf_error("$setCutPoints: at most %u cut points per column",
                 static_cast<unsigned int>(bartcore::maxNumCutsRepresentable));
      // an ordinal column with no cut point is not a state the store can hold:
      // its own validator refuses one, so the sampler could not restore itself
      if (numCuts < 1)
        Rf_error("$setCutPoints: requires at least one cut point per "
                 "column");
      // a stored split names its cut by value, and on a grid that repeats a
      // value a restore cannot tell which index it was drawn on, so every
      // grid strictly increases (the R method has sorted it). No grid a
      // sampler holds repeats a value, so the one a column holds passes as
      // any other does
      const double* cuts = REAL(cutsExpr);
      for (R_xlen_t i = 0; i < numCuts; ++i)
        if (bartcore::isNA(cuts[i]))
          Rf_error("$setCutPoints: 'cuts' must not contain NA or NaN");
      // a row goes left when its value is at most the cut, so a cut at Inf
      // never splits, and one at -Inf sends left only the rows at -Inf, which
      // a cut at -DBL_MAX also sends left with any row at -DBL_MAX; neither
      // infinity is a grid the sampler's record can hold
      for (R_xlen_t i = 0; i < numCuts; ++i)
        if (!std::isfinite(cuts[i])) {
          if (cuts[i] > 0.0)
            Rf_error("$setCutPoints: 'cuts' must be finite; a cut at Inf "
                     "never splits, and a cut at .Machine$double.xmax "
                     "separates values at Inf");
          Rf_error("$setCutPoints: 'cuts' must be finite; a cut at "
                   "-.Machine$double.xmax separates values at -Inf");
        }
      if (!bartcore::cutGridIsValid(cuts, static_cast<size_t>(numCuts)))
        Rf_error("$setCutPoints: a cut point may appear only once in "
                 "'cuts'; for more splits near a value, give a denser grid "
                 "around it");
      cutPoints.push_back(cuts);
      numCutPoints.push_back(static_cast<std::uint32_t>(numCuts));
      columns.push_back(column);
    }
    // a whole list over factor columns alone names nothing to install
    if (columns.empty()) return R_NilValue;

    holder.sampler->setCutPoints(cutPoints.data(), numCutPoints.data(),
                                 columns.data(), columns.size(),
                                 currentPredictors, placement);
    return R_NilValue;
  });
}

SEXP bartcore_updatePredictorPerObservation(SEXP ptrExpr, SEXP dataExpr,
                                            SEXP xExpr, SEXP columnExpr) {
  // the engine's refusal of a leaf covariate's values is held across
  // PutRNGstate, which can raise
  return unwindProtect(
    [&, refused = std::optional<bartcore::LeafStandardizationError>{}]()
      mutable -> SEXP {
    BartcoreHolder& holder(holderFromExpression(ptrExpr));
    bartcore::SamplerShape shape = holder.sampler->shape();
    // the session's cell guard caches every forest AND the variance forest,
    // pruned to the trees the column can move, so every sampler shape takes
    // this entry: a row installs only where no leaf of any tree would empty
    // and no monotone tree's leaf values would be left out of order
    refuseMutationOnView(*holder.sampler, "$setPredictor");
    size_t numObservations = shape.numObservations;

    if (static_cast<size_t>(Rf_xlength(xExpr)) != numObservations)
      Rf_error("$setPredictor: requires one value per observation");
    int column = Rf_asInteger(columnExpr);
    if (column < 1 || static_cast<size_t>(column) > shape.numPredictors)
      Rf_error("$setPredictor: column out of range");
    // per-observation replacement writes one cell at a time, which a sparse
    // column's rank storage cannot take without an O(nnz) shift per cell; the
    // sparse mutation path is whole-column, so a CSC-backed target is refused
    // by name (replace it wholesale with updatePredictor). Dense-backed
    // columns of a mixed store - the IRT latent-in-a-sparse-design case - stay
    // open.
    if (holder.sampler->data().columnIsCscBacked(
          static_cast<size_t>(column - 1)))
      Rf_error("$setPredictor: per-observation updates "
               "require a dense-backed column; a sparse column fixes its "
               "nonzero pattern per cell - replace the whole column with "
               "$setPredictor");
    validateColumnValues(holder.sampler->data(),
                         static_cast<size_t>(column - 1), REAL(xExpr),
                         numObservations);

    // R's, so freed on a raise as on the return: GetRNGstate raises on a
    // malformed .Random.seed
    bool* installed =
      reinterpret_cast<bool*>(R_alloc(numObservations, sizeof(bool)));

    bool treesAreValid = false;
    GetRNGstate();  // scan-order permutation
    try {
      treesAreValid = holder.sampler->updatePredictorPerObservation(
        REAL(xExpr), static_cast<size_t>(column - 1), installed);
    } catch (const bartcore::LeafStandardizationError& error) {
      refused = error;
    }
    PutRNGstate();
    // worded once R's stream is handed back and the handler left, as the
    // wording reads the data object
    if (refused)
      throw std::runtime_error(bartcore_bridge::leafStandardizationMessage(
        dataExpr, *refused, refused->column, shape.usesFunctionLeaves,
        bartcore_bridge::LeafRefusalDoor::setPredictor,
        bartcore_bridge::LeafConstantsSource::sampler));

    // The sequential guard admits no empty leaf and no monotone tree out of
    // order, so an invalid rebuild is an internal invariant violation; fail
    // loudly rather than leave the sampler in an invalid state.
    if (!treesAreValid) Rf_error("$setPredictor left a tree invalid");

    SEXP result = PROTECT(
      Rf_allocVector(LGLSXP, static_cast<R_xlen_t>(numObservations)));
    for (size_t i = 0; i < numObservations; ++i)
      LOGICAL(result)[i] = installed[i] ? TRUE : FALSE;
    UNPROTECT(1);
    return result;
  });
}

SEXP bartcore_updatePredictorPerObservationJointly(SEXP ptrsExpr,
                                                   SEXP datasExpr, SEXP xExpr,
                                                   SEXP columnsExpr) {
  return unwindProtect(
    [&, samplers = std::vector<bartcore::SamplerBase*>{},
     columns = std::vector<size_t>{},
     refused = std::optional<bartcore::JointLeafStandardizationError>{}]()
      mutable -> SEXP {
    size_t numSamplers = static_cast<size_t>(Rf_xlength(ptrsExpr));
    if (numSamplers == 0 ||
        static_cast<size_t>(Rf_xlength(columnsExpr)) != numSamplers)
      Rf_error("updatePredictorPerObservationJointly(): requires one "
               "column per sampler");

    samplers.resize(numSamplers);
    columns.resize(numSamplers);
    for (size_t k = 0; k < numSamplers; ++k) {
      BartcoreHolder& holder(
        holderFromExpression(VECTOR_ELT(ptrsExpr, static_cast<R_xlen_t>(k))));
      // unguarded, as the single-sampler entry above
      refuseMutationOnView(
        *holder.sampler, "updatePredictorPerObservationJointly()");
      samplers[k] = holder.sampler.get();
      int column = INTEGER(columnsExpr)[k];
      if (column < 1 ||
          static_cast<size_t>(column) > samplers[k]->shape().numPredictors)
        Rf_error("updatePredictorPerObservationJointly(): column out of "
                 "range");
      // per-observation cell writes need a dense-backed target (see the
      // single-sampler entry point)
      if (samplers[k]->data().columnIsCscBacked(static_cast<size_t>(column - 1)))
        Rf_error("updatePredictorPerObservationJointly(): per-"
                 "observation updates require a dense-backed column; replace a "
                 "sparse column wholesale with $setPredictor");
      columns[k] = static_cast<size_t>(column - 1);
    }

    size_t numObservations = samplers[0]->shape().numObservations;
    for (size_t k = 1; k < numSamplers; ++k)
      if (samplers[k]->shape().numObservations != numObservations)
        Rf_error("updatePredictorPerObservationJointly(): requires "
                 "index-aligned samplers");
    if (static_cast<size_t>(Rf_xlength(xExpr)) != numObservations)
      Rf_error("updatePredictorPerObservationJointly(): requires one "
               "value per observation");
    for (size_t k = 0; k < numSamplers; ++k)
      validateColumnValues(samplers[k]->data(), columns[k], REAL(xExpr),
                           numObservations);

    // R's, as in the single-sampler entry
    bool* installed =
      reinterpret_cast<bool*>(R_alloc(numObservations, sizeof(bool)));

    bool treesAreValid = false;
    GetRNGstate();  // scan-order permutation
    try {
      treesAreValid = bartcore::updatePredictorPerObservationJointly(
        samplers.data(), numSamplers, REAL(xExpr), columns.data(), installed);
    } catch (const bartcore::JointLeafStandardizationError& error) {
      refused = error;
    }
    PutRNGstate();
    // named in the refusing sampler's data object, once R's stream is handed
    // back and the handler left, as the single-sampler entry words its own
    if (refused)
      throw std::runtime_error(bartcore_bridge::leafStandardizationMessage(
        VECTOR_ELT(datasExpr, static_cast<R_xlen_t>(refused->sampler)),
        *refused, refused->column,
        samplers[refused->sampler]->shape().usesFunctionLeaves,
        bartcore_bridge::LeafRefusalDoor::joint,
        bartcore_bridge::LeafConstantsSource::sampler));

    if (!treesAreValid)
      Rf_error("updatePredictorPerObservationJointly() left a tree invalid");

    SEXP result = PROTECT(
      Rf_allocVector(LGLSXP, static_cast<R_xlen_t>(numObservations)));
    for (size_t i = 0; i < numObservations; ++i)
      LOGICAL(result)[i] = installed[i] ? TRUE : FALSE;
    UNPROTECT(1);
    return result;
  });
}

// State serialization. The returned object is engine-specific and opaque: one
// list per chain (flattened live and saved trees with each forest's k and leaf
// scale, original-scale sigma, the response transform at capture, latents and
// their per-family companions, glue and dart state, and the serialized
// rng), with the store's cut points, the saved-tree write position, the draws
// it is read against, and the format version as attributes. Restore reinstalls
// the captured transform - a scale setOffset(updateScale) moved after creation
// survives - and rebuilds the rest canonically, partitions and fits from the
// trees, so a restored sampler continues EQUIVALENTLY, not bitwise.

// flattened trees as parallel R vectors: concatenated 1-based-with-(-1)
// variables, tagged 8-byte payloads, per-tree node counts, and flags (the
// missing direction plus the payload tag). The payload is a raw word rather
// than a REALSXP because an inline categorical mask is a uint64 whose bits a
// numeric might normalize; leaf and ordinal payloads are the doubles they were
static void storeFlatTrees(SEXP chainExpr, int variablesSlot, int valuesSlot,
                           int sizesSlot, int flagsSlot,
                           const std::vector<std::vector<bartcore::FlatNode>>& trees) {
  R_xlen_t totalNumNodes = 0;
  for (const std::vector<bartcore::FlatNode>& tree : trees)
    totalNumNodes += static_cast<R_xlen_t>(tree.size());

  SET_VECTOR_ELT(chainExpr, variablesSlot,
                 Rf_allocVector(INTSXP, totalNumNodes));
  SET_VECTOR_ELT(chainExpr, valuesSlot,
                 Rf_allocVector(RAWSXP, totalNumNodes * 8));
  SET_VECTOR_ELT(chainExpr, sizesSlot,
                 Rf_allocVector(INTSXP, static_cast<R_xlen_t>(trees.size())));
  SET_VECTOR_ELT(chainExpr, flagsSlot, Rf_allocVector(RAWSXP, totalNumNodes));

  int* variables = INTEGER(VECTOR_ELT(chainExpr, variablesSlot));
  Rbyte* values = RAW(VECTOR_ELT(chainExpr, valuesSlot));
  int* sizes = INTEGER(VECTOR_ELT(chainExpr, sizesSlot));
  Rbyte* flags = RAW(VECTOR_ELT(chainExpr, flagsSlot));
  R_xlen_t offset = 0;
  for (size_t t = 0; t < trees.size(); ++t) {
    sizes[t] = static_cast<int>(trees[t].size());
    for (const bartcore::FlatNode& node : trees[t]) {
      variables[offset] = node.variable >= 0 ? node.variable + 1
                                             : node.variable;
      std::memcpy(values + offset * 8, &node.value, 8);
      flags[offset] = node.flags;
      ++offset;
    }
  }
}

// linear-leaf slope arrays as one concatenated R vector; each tree's block
// holds numSlopes doubles per leaf in pre-order, splittable by the tree
// sizes ((m + 1) / 2 leaves for m records)
static void storeTreeParams(SEXP chainExpr, int paramsSlot,
                            const std::vector<std::vector<double>>& params) {
  R_xlen_t totalNumParams = 0;
  for (const std::vector<double>& treeParams : params)
    totalNumParams += static_cast<R_xlen_t>(treeParams.size());

  SET_VECTOR_ELT(chainExpr, paramsSlot,
                 Rf_allocVector(REALSXP, totalNumParams));
  double* out = REAL(VECTOR_ELT(chainExpr, paramsSlot));
  for (const std::vector<double>& treeParams : params) {
    std::memcpy(out, treeParams.data(), treeParams.size() * sizeof(double));
    out += treeParams.size();
  }
}

// pooled categorical mask channels as one raw vector, each word written
// explicitly little-endian (raw bytes serialize portably where NaN payloads
// in a numeric might not), concatenated across trees; splittable by walking
// each tree's rules against the store's category counts
static void storeTreeMasks(
    SEXP chainExpr, int masksSlot,
    const std::vector<std::vector<std::uint64_t>>& masks) {
  R_xlen_t totalNumWords = 0;
  for (const std::vector<std::uint64_t>& treeMasks : masks)
    totalNumWords += static_cast<R_xlen_t>(treeMasks.size());

  SET_VECTOR_ELT(chainExpr, masksSlot,
                 Rf_allocVector(RAWSXP, totalNumWords * 8));
  Rbyte* out = RAW(VECTOR_ELT(chainExpr, masksSlot));
  for (const std::vector<std::uint64_t>& treeMasks : masks)
    for (std::uint64_t word : treeMasks)
      for (int b = 0; b < 8; ++b)
        *out++ = static_cast<Rbyte>((word >> (8 * b)) & 0xFFu);
}

// The layout a state's flat trees are read in: by column, the side-channel
// words a split on it takes where the column is pooled, 0 for every other.
// A state written by a sampler on these columns has the store's.
static std::vector<size_t> pooledMaskWords(const bartcore::ColumnStore& store) {
  std::vector<size_t> words(store.numPredictors, 0);
  for (size_t j = 0; j < store.numPredictors; ++j)
    if (store.columnIsPooled(j))
      words[j] = bartcore::maskWordsForCount(store.categoryCounts[j]);
  return words;
}

// the number of side-channel words a flattened tree's rules occupy
static size_t maskWordsForFlatTree(
    const std::vector<bartcore::FlatNode>& tree,
    const std::vector<size_t>& layout) {
  size_t numWords = 0;
  for (const bartcore::FlatNode& node : tree) {
    if (node.variable < 0) continue;
    size_t j = static_cast<size_t>(node.variable);
    if (j < layout.size()) numWords += layout[j];
  }
  return numWords;
}

static bool readTreeMasks(
    SEXP masksExpr, const std::vector<std::vector<bartcore::FlatNode>>& trees,
    const std::vector<size_t>& layout,
    std::vector<std::vector<std::uint64_t>>& masks,
    const char** errorMessage) {
  R_xlen_t totalNumWords = 0;
  for (const std::vector<bartcore::FlatNode>& tree : trees)
    totalNumWords += static_cast<R_xlen_t>(maskWordsForFlatTree(tree, layout));

  if (Rf_isNull(masksExpr) || TYPEOF(masksExpr) != RAWSXP ||
      Rf_xlength(masksExpr) != totalNumWords * 8) {
    *errorMessage = "malformed category masks in bartcore state";
    return false;
  }

  const Rbyte* in = RAW(masksExpr);
  masks.resize(trees.size());
  for (size_t t = 0; t < trees.size(); ++t) {
    size_t numWords = maskWordsForFlatTree(trees[t], layout);
    masks[t].resize(numWords);
    for (size_t w = 0; w < numWords; ++w) {
      std::uint64_t word = 0;
      for (int b = 0; b < 8; ++b)
        word |= static_cast<std::uint64_t>(*in++) << (8 * b);
      masks[t][w] = word;
    }
  }
  return true;
}

static bool readTreeParams(
    SEXP paramsExpr,
    const std::vector<std::vector<bartcore::FlatNode>>& trees,
    size_t numSlopes, std::vector<std::vector<double>>& params,
    const char** errorMessage) {
  R_xlen_t totalNumParams = 0;
  for (const std::vector<bartcore::FlatNode>& tree : trees)
    totalNumParams +=
      static_cast<R_xlen_t>(((tree.size() + 1) / 2) * numSlopes);

  if (Rf_isNull(paramsExpr) || !Rf_isReal(paramsExpr) ||
      Rf_xlength(paramsExpr) != totalNumParams) {
    *errorMessage = "malformed leaf parameters in bartcore state";
    return false;
  }

  const double* values = REAL(paramsExpr);
  params.resize(trees.size());
  for (size_t t = 0; t < trees.size(); ++t) {
    size_t numParams = ((trees[t].size() + 1) / 2) * numSlopes;
    params[t].assign(values, values + numParams);
    values += numParams;
  }
  return true;
}

// function-valued live-tree parameters: one fits slab of numObservations
// doubles per tree, in observation order
static bool readFunctionTreeParams(
    SEXP paramsExpr, size_t numTrees, size_t numObservations,
    std::vector<std::vector<double>>& params, const char** errorMessage) {
  if (Rf_isNull(paramsExpr) || !Rf_isReal(paramsExpr) ||
      static_cast<size_t>(Rf_xlength(paramsExpr)) !=
        numTrees * numObservations) {
    *errorMessage = "malformed leaf parameters in bartcore state";
    return false;
  }
  const double* values = REAL(paramsExpr);
  params.resize(numTrees);
  for (size_t t = 0; t < numTrees; ++t) {
    params[t].assign(values, values + numObservations);
    values += numObservations;
  }
  return true;
}

// function-valued saved side channels: variable-length per-leaf blocks (see
// computeFunctionBlockOffsets), split by walking each tree's leaf count;
// the engine's stateIsValid re-validates against the rebuilt trees
static bool readFunctionSavedParams(
    SEXP paramsExpr, const std::vector<std::vector<bartcore::FlatNode>>& trees,
    size_t numCovariates, std::vector<std::vector<double>>& params,
    const char** errorMessage) {
  if (Rf_isNull(paramsExpr) || !Rf_isReal(paramsExpr)) {
    *errorMessage = "malformed leaf parameters in bartcore state";
    return false;
  }
  const double* values = REAL(paramsExpr);
  size_t length = static_cast<size_t>(Rf_xlength(paramsExpr));
  size_t cursor = 0;
  params.resize(trees.size());
  for (size_t t = 0; t < trees.size(); ++t) {
    size_t numLeaves = (trees[t].size() + 1) / 2;
    size_t start = cursor;
    for (size_t b = 0; b < numLeaves; ++b) {
      if (cursor >= length) {
        *errorMessage = "malformed leaf parameters in bartcore state";
        return false;
      }
      double count = values[cursor];
      // 1.0e8 is a defensive sanity cap so a corrupt count cannot drive the
      // width computation below into an absurd allocation
      if (!(count >= 0.0) || count != std::floor(count) || count > 1.0e8) {
        *errorMessage = "malformed leaf parameters in bartcore state";
        return false;
      }
      size_t width = count == 0.0
        ? 2
        : 1 + static_cast<size_t>(count) * (1 + numCovariates);
      if (cursor + width > length) {
        *errorMessage = "malformed leaf parameters in bartcore state";
        return false;
      }
      cursor += width;
    }
    params[t].assign(values + start, values + cursor);
  }
  if (cursor != length) {
    *errorMessage = "malformed leaf parameters in bartcore state";
    return false;
  }
  return true;
}

// the inverse; errorMessage is set instead of erroring so callers can clean
// up C++ state first. A pooled node's numMaskWords is re-derived from the
// layout (pooledMaskWords) here so raw-value replay of a restored saved tree
// has its clamp
static bool readFlatTrees(SEXP variablesExpr, SEXP valuesExpr, SEXP sizesExpr,
                          SEXP flagsExpr, const std::vector<size_t>& layout,
                          std::vector<std::vector<bartcore::FlatNode>>& trees,
                          const char** errorMessage) {
  if (!Rf_isInteger(variablesExpr) || TYPEOF(valuesExpr) != RAWSXP ||
      !Rf_isInteger(sizesExpr) ||
      Rf_xlength(valuesExpr) != Rf_xlength(variablesExpr) * 8 ||
      (!Rf_isNull(flagsExpr) &&
       (TYPEOF(flagsExpr) != RAWSXP ||
        Rf_xlength(flagsExpr) != Rf_xlength(variablesExpr)))) {
    *errorMessage = "malformed trees in bartcore state";
    return false;
  }
  const Rbyte* flags = Rf_isNull(flagsExpr) ? NULL : RAW(flagsExpr);
  R_xlen_t numTrees = Rf_xlength(sizesExpr);
  const int* variables = INTEGER(variablesExpr);
  const Rbyte* values = RAW(valuesExpr);
  const int* sizes = INTEGER(sizesExpr);

  R_xlen_t totalNumNodes = 0;
  for (R_xlen_t t = 0; t < numTrees; ++t) {
    if (sizes[t] < 1) {
      *errorMessage = "malformed trees in bartcore state";
      return false;
    }
    totalNumNodes += sizes[t];
  }
  if (totalNumNodes != Rf_xlength(variablesExpr)) {
    *errorMessage = "malformed trees in bartcore state";
    return false;
  }

  trees.resize(static_cast<size_t>(numTrees));
  R_xlen_t offset = 0;
  for (R_xlen_t t = 0; t < numTrees; ++t) {
    trees[static_cast<size_t>(t)].resize(static_cast<size_t>(sizes[t]));
    for (int k = 0; k < sizes[t]; ++k) {
      bartcore::FlatNode& node(trees[static_cast<size_t>(t)]
                                    [static_cast<size_t>(k)]);
      int variable = variables[offset];
      node.variable = variable >= 1 ? variable - 1 : bartcore::invalidVariable;
      std::memcpy(&node.value, values + offset * 8, 8);
      node.flags = flags != NULL ? static_cast<std::uint8_t>(flags[offset]) : 0;
      if (node.variable >= 0 &&
          static_cast<size_t>(node.variable) < layout.size())
        node.numMaskWords = static_cast<std::uint32_t>(
          layout[static_cast<size_t>(node.variable)]);
      ++offset;
    }
  }
  return true;
}

SEXP bartcore_storeState(SEXP ptrExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  return bartcore_bridge::storeState(*holder.sampler);
}

// Returns 0 for a state declined, 1 for one installed and 2 for one
// installed onto cut points or weights other than the ones it records.
// levelOrderExpr is NULL or, for each forest, NULL or the stored position of
// each of the forest's coefficients in the sampler's order, the caller having
// matched a factor's levels by name.
SEXP bartcore_setState(SEXP ptrExpr, SEXP stateExpr,
                       SEXP currentPredictorsExpr,
                       SEXP adoptStoreCapacityExpr, SEXP forceExpr,
                       SEXP levelOrderExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  // a forced install that moves a state's splits onto the sampler's grid
  // re-quantizes from raw values, which views lack; no other install reads
  // them, and the refusal is one rule for every call
  refuseMutationOnView(*holder.sampler, "$setState");
  // it re-quantizes dense columns from the supplied data@x, column by column
  // where the grids differ, so a null source is harmless elsewhere
  const double* currentPredictors =
    Rf_isReal(currentPredictorsExpr) ? REAL(currentPredictorsExpr) : NULL;
  // TRUE only from a re-creation: its control may not record a store the
  // flat API sized. A live $setState keeps the sampler's own capacity
  bool gridDiffers = false;
  bool installed =
    bartcore_bridge::setState(*holder.sampler, stateExpr, currentPredictors,
                              Rf_asLogical(adoptStoreCapacityExpr) == TRUE,
                              Rf_asLogical(forceExpr) == TRUE,
                              &gridDiffers, levelOrderExpr);
  return Rf_ScalarInteger(!installed ? 0 : gridDiffers ? 2 : 1);
}

// The sampler's response transform, (min, max) as a state's fit.scale holds
// it: the host's record of the scale the leaf prior's k is relative to. A
// non-NULL record makes it the sampler's and moves the chains there
// (Sampler::setAnchor); the pair in force is returned either way. A
// record is two finite numbers, the second not below the first; an equal pair
// is a constant response's, which the count family's shift never is.
SEXP bartcore_anchor(SEXP ptrExpr, SEXP recordExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  if (!Rf_isNull(recordExpr)) {
    const double* record =
      Rf_isReal(recordExpr) && Rf_xlength(recordExpr) == 2 ? REAL(recordExpr)
                                                            : nullptr;
    bool count =
      holder.sampler->shape().family == bartcore::ResponseFamily::nbinom;
    if (record == nullptr || !std::isfinite(record[0]) ||
        !std::isfinite(record[1]) || record[1] < record[0] ||
        (count && record[1] == record[0]))
      Rf_error("the data's response.range record must be two finite "
               "numbers, the second %s the first",
               count ? "above" : "not below");
    holder.sampler->setAnchor(record[0], record[1]);
  }
  SEXP resultExpr = PROTECT(Rf_allocVector(REALSXP, 2));
  holder.sampler->getAnchor(REAL(resultExpr)[0], REAL(resultExpr)[1]);
  UNPROTECT(1);
  return resultExpr;
}

// The values the sampler derived from its data, as the data object records
// them: list(cutPoints, response.range, forest.calibration, standardization).
// cutPoints has one entry per predictor, NULL on an unordered factor, a
// weighted grid carrying its weights as the entry's "mass" attribute;
// response.range is (min, max), NULL on a family that reads none;
// forest.calibration is c(anchor, unit), NULL off a calibration map;
// standardization is list(list(center, scale)) for a forest of linear leaves,
// with lengthscale beside them for gp leaves whose model supplies none, a
// scale NA for a column without spread, and NULL where no leaf takes a
// covariate. R keys the covariates. withGridsExpr FALSE leaves cutPoints
// NULL and reads no grid, for a call that moves none.
SEXP bartcore_derivedRecords(SEXP ptrExpr, SEXP withGridsExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::DerivedRecords records;
  records.withGrids = Rf_asLogical(withGridsExpr) != FALSE;
  holder.sampler->derivedRecords(records);
  // a fifth entry, not a record, only where a leaf covariate's numbers were
  // read from every row for want of a row in the likelihood, so the list is
  // otherwise the record a data object carries
  bool fromAllRows = false;
  for (std::uint8_t flag : records.leafFromAllRows)
    fromAllRows = fromAllRows || flag != 0;
  const char* names[] = {"cutPoints", "response.range", "forest.calibration",
                         "standardization",
                         fromAllRows ? "standardization.all.rows" : "", ""};
  SEXP resultExpr = PROTECT(Rf_mkNamed(VECSXP, names));
  if (fromAllRows) {
    SEXP flagsExpr = Rf_allocVector(
      LGLSXP, static_cast<R_xlen_t>(records.leafFromAllRows.size()));
    SET_VECTOR_ELT(resultExpr, 4, flagsExpr);
    for (size_t j = 0; j < records.leafFromAllRows.size(); ++j)
      LOGICAL(flagsExpr)[j] = records.leafFromAllRows[j] != 0 ? TRUE : FALSE;
  }
  // empty unless the grids were read, so the loop below fills nothing
  size_t numPredictors = records.cutPoints.size();
  SEXP gridsExpr = R_NilValue;
  if (records.withGrids) {
    gridsExpr = Rf_allocVector(VECSXP, static_cast<R_xlen_t>(numPredictors));
    SET_VECTOR_ELT(resultExpr, 0, gridsExpr);
  }
  SEXP massSymbol = Rf_install("mass");
  for (size_t j = 0; j < numPredictors; ++j) {
    const std::vector<double>& points = records.cutPoints[j];
    if (points.empty()) continue;
    SEXP pointsExpr = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(points.size()));
    SET_VECTOR_ELT(gridsExpr, static_cast<R_xlen_t>(j), pointsExpr);
    std::memcpy(REAL(pointsExpr), points.data(), points.size() * sizeof(double));
    const std::vector<double>& mass = records.cutMass[j];
    if (mass.empty()) continue;
    SEXP massExpr = PROTECT(
      Rf_allocVector(REALSXP, static_cast<R_xlen_t>(mass.size())));
    std::memcpy(REAL(massExpr), mass.data(), mass.size() * sizeof(double));
    Rf_setAttrib(pointsExpr, massSymbol, massExpr);
    UNPROTECT(1);
  }
  if (records.hasRange) {
    SEXP rangeExpr = Rf_allocVector(REALSXP, 2);
    SET_VECTOR_ELT(resultExpr, 1, rangeExpr);
    REAL(rangeExpr)[0] = records.rangeMin;
    REAL(rangeExpr)[1] = records.rangeMax;
  }
  if (!std::isnan(records.forestAnchor)) {
    const char* calibrationNames[] = {"anchor", "unit"};
    SEXP calibrationExpr = Rf_allocVector(REALSXP, 2);
    SET_VECTOR_ELT(resultExpr, 2, calibrationExpr);
    REAL(calibrationExpr)[0] = records.forestAnchor;
    REAL(calibrationExpr)[1] = records.forestUnit;
    SEXP calibrationNamesExpr = PROTECT(Rf_allocVector(STRSXP, 2));
    for (int k = 0; k < 2; ++k)
      SET_STRING_ELT(calibrationNamesExpr, k, Rf_mkChar(calibrationNames[k]));
    Rf_setAttrib(calibrationExpr, R_NamesSymbol, calibrationNamesExpr);
    UNPROTECT(1);
  }
  if (!records.leafCenters.empty()) {
    int numEntries = records.leafLengthscales.empty() ? 2 : 3;
    const char* entryNames[] = {
      "center", "scale", numEntries == 3 ? "lengthscale" : "", ""};
    const std::vector<double>* values[] = {
      &records.leafCenters, &records.leafScales, &records.leafLengthscales};
    SEXP forestsExpr = Rf_allocVector(VECSXP, 1);
    SET_VECTOR_ELT(resultExpr, 3, forestsExpr);
    SEXP entryExpr = Rf_mkNamed(VECSXP, entryNames);
    SET_VECTOR_ELT(forestsExpr, 0, entryExpr);
    for (int k = 0; k < numEntries; ++k) {
      SEXP valuesExpr = Rf_allocVector(
        REALSXP, static_cast<R_xlen_t>(values[k]->size()));
      SET_VECTOR_ELT(entryExpr, k, valuesExpr);
      // a scale without spread is NA, as a state writes it
      for (size_t j = 0; j < values[k]->size(); ++j)
        REAL(valuesExpr)[j] =
          ISNAN((*values[k])[j]) ? NA_REAL : (*values[k])[j];
    }
  }
  UNPROTECT(1);
  return resultExpr;
}

// The warm start's report, a list. 'installed' is FALSE only for a donor an
// unforced call declined, and the rest then says nothing. 'altered': whether
// the donor went in other than as it holds its trees and leaf values.
// 'trees' and 'variance.trees': integer matrices of one row per chain, the
// donor's trees offered and those taken and, of those taken, the ones moved
// to other cut points, cut back, a monotone tree collapsed into order
// included, or left without a side for missing values, each tree counted
// once, and the single leaves that fill a forest of more trees than the
// donor's; 'variance.trees' is NULL where no variance tree is offered, the
// sampler having no variance forest or starting its own fresh.
// 'fits.cold': function fits started at 0. 'slopes': 1 for a linear donor's
// slopes left behind, 2 for slopes started at 0 under a constant donor, else
// 0. 'dart' and 'variance': 1 for this sampler's own part started as a new
// fit's, 2 for the donor's left behind, else 0. Everything is allocated before the install, which then only writes
// into it.
SEXP bartcore_installForests(SEXP ptrExpr, SEXP donorStateExpr,
                             SEXP samplesExpr, SEXP currentPredictorsExpr,
                             SEXP forceExpr, SEXP mapsExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  // a forced install of a donor recorded on other cut points re-quantizes
  // from raw values, which views lack; the refusal is one rule for every call
  refuseMutationOnView(*holder.sampler, "$installTrees");
  refuseMultiForestWarmStart(*holder.sampler, "$installTrees");
  const double* currentPredictors =
    Rf_isReal(currentPredictorsExpr) ? REAL(currentPredictorsExpr) : NULL;
  const char* names[] = {"installed", "altered", "trees", "variance.trees",
                         "fits.cold", "slopes", "dart", "variance", ""};
  const char* countNames[] = {"offered", "taken", "moved", "cut.back",
                              "side.dropped", "single.leaves"};
  int numChains = static_cast<int>(holder.sampler->shape().numChains);
  SEXP resultExpr = PROTECT(Rf_mkNamed(VECSXP, names));
  SEXP countNamesExpr = PROTECT(Rf_allocVector(STRSXP, 6));
  for (int k = 0; k < 6; ++k)
    SET_STRING_ELT(countNamesExpr, k, Rf_mkChar(countNames[k]));
  SEXP dimNamesExpr = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(dimNamesExpr, 1, countNamesExpr);
  for (int k = 2; k <= 3; ++k) {
    SEXP countsExpr = Rf_allocMatrix(INTSXP, numChains, 6);
    SET_VECTOR_ELT(resultExpr, k, countsExpr);
    std::memset(INTEGER(countsExpr), 0, sizeof(int) * 6 * numChains);
    Rf_setAttrib(countsExpr, R_DimNamesSymbol, dimNamesExpr);
  }
  // vectors of the report's own: a scalar logical made by R is one shared
  // object per value and is not to be written
  for (int k : {0, 1, 4, 5, 6, 7}) {
    SEXP flagExpr = Rf_allocVector(k >= 5 ? INTSXP : LGLSXP, 1);
    SET_VECTOR_ELT(resultExpr, k, flagExpr);
    INTEGER(flagExpr)[0] = 0;
  }
  LOGICAL(VECTOR_ELT(resultExpr, 0))[0] = bartcore_bridge::installForests(
    *holder.sampler, donorStateExpr, samplesExpr, mapsExpr, currentPredictors,
    Rf_asLogical(forceExpr) == TRUE, resultExpr);
  UNPROTECT(3);
  return resultExpr;
}

// The shared tail of both predict entrances: allocate the surface's result
// shape, replay the borrowed view into it, and add the offset. The view's rows
// are the result's rows either flavor, so the dense and resident-sparse paths
// differ only in how the view was built. numThreads is the replay's
// per-call worker count; the offset add and the variance clone below are
// serial passes over the same output, so the bridge's own serial share is one
// pass against the replay's numTrees.
static SEXP predictFromSource(bartcore::SamplerBase& sampler,
                              const bartcore::SamplerShape& shape,
                              const bartcore::PredictorSource& source,
                              SEXP offsetExpr, size_t numThreads) {
  size_t numTestObservations = source.numRows;
  if (numTestObservations == 0) Rf_error("predict: requires rows");

  refuseEmptyTreeStore(sampler, "predict");

  size_t capacity = shape.savedTreeCapacity;
  size_t numChains = shape.numChains;
  // the draw axis is what the store has RECORDED, oldest first, not its
  // capacity: a run short of capacity reports the draws it made
  size_t numSamples = capacity > 0 ? shape.numSavedDraws : 1;
  size_t numLocations = shape.numReportedLocations;

  // The offset takes the shape of the surface. A multi-location (multinomial
  // softmax) surface reports probabilities, not an additive latent scale, so
  // the offset is a PER-CATEGORY nNew x K matrix entering the raw fits before
  // the blend - the only place a shift means anything under a softmax. A flat
  // vector stays refused there, and truthfully: after the blend it would move
  // the values off the simplex, and before it a common per-observation shift is
  // the softmax's own null direction. Every other surface takes the flat form,
  // added to the replayed fits below.
  const double* offset = NULL;
  const double* categoryOffset = NULL;
  if (!Rf_isNull(offsetExpr)) {
    if (numLocations > 1) {
      if (Rf_isNull(Rf_getAttrib(offsetExpr, R_DimSymbol)))
        Rf_error("predict: a flat offset is undefined for a "
                 "multi-location (multinomial softmax) predict surface, whose "
                 "offset must be a per-category matrix, one row per predicted "
                 "row");
      categoryOffset = validateCategoryOffset(offsetExpr, numTestObservations,
                                              numLocations,
                                              "predict offset");
    } else {
      if (!Rf_isReal(offsetExpr) ||
          static_cast<size_t>(Rf_xlength(offsetExpr)) != numTestObservations)
        Rf_error("predict: offset must have one value per row");
      offset = REAL(offsetExpr);
    }
  }

  int numTestInt = static_cast<int>(numTestObservations);
  SEXP resultExpr;
  if (numLocations > 1) {
    // numTestObservations x numLocations x numSamples (x numChains): the K
    // location dimension inserts between the rows and the slots, so the shape
    // and byte layout match the run's test channel exactly (allocFitsArray)
    int dims[4];
    int numDims = 0;
    dims[numDims++] = numTestInt;
    dims[numDims++] = static_cast<int>(numLocations);
    dims[numDims++] = static_cast<int>(numSamples);
    if (numChains > 1) dims[numDims++] = static_cast<int>(numChains);
    R_xlen_t total = 1;
    for (int d = 0; d < numDims; ++d) total *= dims[d];
    resultExpr = PROTECT(Rf_allocVector(REALSXP, total));
    SEXP dimExpr = Rf_allocVector(INTSXP, numDims);
    for (int d = 0; d < numDims; ++d) INTEGER(dimExpr)[d] = dims[d];
    Rf_setAttrib(resultExpr, R_DimSymbol, dimExpr);
  } else if (capacity > 0) {
    resultExpr = numChains == 1
      ? PROTECT(Rf_allocMatrix(REALSXP, numTestInt,
                               static_cast<int>(numSamples)))
      : PROTECT(Rf_alloc3DArray(REALSXP, numTestInt,
                                static_cast<int>(numSamples),
                                static_cast<int>(numChains)));
  } else {
    resultExpr = numChains == 1
      ? PROTECT(Rf_allocVector(REALSXP,
                               static_cast<R_xlen_t>(numTestObservations)))
      : PROTECT(Rf_allocMatrix(REALSXP, numTestInt,
                               static_cast<int>(numChains)));
  }

  // The fan-out reports a worker's failure as a C++ exception so its unwind
  // frees the replay's buffers; the entry's guard raises it once nothing of
  // the engine's is left live. See Sampler::fanOutPredictSlabs.
  sampler.predict(source, numTestObservations, categoryOffset, numThreads,
                  REAL(resultExpr));

  if (offset != NULL) {
    for (size_t slab = 0; slab < numSamples * numChains; ++slab)
      misc_addVectorsInPlace(offset, numTestObservations,
                             REAL(resultExpr) + slab * numTestObservations);
  }

  // heteroscedastic: the variance surface s^2(x) rides alongside f(x) as a
  // named list (mean, variance), same shape (gaussian, single location). Off a
  // variance forest the bare mean array returns, backward-compatible. Predict
  // needs saved trees, so a null-capacity variance forest has nothing to replay.
  if (shape.hasVarianceForest && capacity > 0) {
    SEXP varianceExpr = PROTECT(Rf_duplicate(resultExpr));  // clone the shape
    sampler.predictVariance(source, numTestObservations, numThreads,
                            REAL(varianceExpr));
    SEXP listExpr = PROTECT(Rf_allocVector(VECSXP, 2));
    SET_VECTOR_ELT(listExpr, 0, resultExpr);
    SET_VECTOR_ELT(listExpr, 1, varianceExpr);
    SEXP namesExpr = PROTECT(Rf_allocVector(STRSXP, 2));
    SET_STRING_ELT(namesExpr, 0, Rf_mkChar("mean"));
    SET_STRING_ELT(namesExpr, 1, Rf_mkChar("variance"));
    Rf_setAttrib(listExpr, R_NamesSymbol, namesExpr);
    UNPROTECT(4);  // resultExpr, varianceExpr, listExpr, namesExpr
    return listExpr;
  }

  UNPROTECT(1);
  return resultExpr;
}

// Fits for new data on the original response scale (a binary response gives
// the latent scale). With keepTrees the saved trees produce
// numTestObservations x numSamples (x numChains) fits; without, the live
// trees produce a single set per chain. A multi-location combiner
// (multinomial: K softmax channels) inserts the K dimension between the rows
// and the samples, matching the run's test channel. offset, when non-null, is
// added to every sample's fits - or, on a multi-location surface, is the
// nNew x K matrix each replay adds to its raw fits before the softmax, since
// probabilities admit no additive shift. A dense matrix, a dgCMatrix, and a
// dbartsMixedMatrix all predict; only the dense one is materialized, and it was
// already.
SEXP bartcore_predict(SEXP ptrExpr, SEXP xTestExpr, SEXP offsetExpr,
                      SEXP nThreadsExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerBase& sampler(*holder.sampler);
  bartcore::SamplerShape shape = sampler.shape();

  // a per-call worker count, not a stored one; the engine partitions the
  // replay by (chain, draw) and reports the same numbers at every value
  size_t numThreads = static_cast<size_t>(
    rc_getInt(nThreadsExpr, "number of threads", RC_LENGTH | RC_EQ,
              rc_asRLength(1), RC_VALUE | RC_GEQ, 1, RC_NA | RC_NO, RC_END));

  // predict() sums only the first forest, so an amplitude coupling's
  // prediction would drop every other forest and the glue; refuse it for the
  // same reason its recorded test fits are undefined.
  refuseUndefinedTestFits(sampler, "predict");
  // The rows are the CALLER's, so the offset must be too: predict never reads
  // the sampler's resident category offsets, whose rows are other rows, and a
  // row-count coincidence between them is not consent. A sampler that models a
  // per-category shift therefore cannot answer here without one being named -
  // and an all-zero matrix is how a caller asks for the offset-free surface.
  // Either resident offset triggers the refusal: a train-only offset predicts
  // the offset-free surface just as wrongly as a test-only one would.
  if ((!holder.ownedCategoryOffset.empty() ||
       !holder.ownedCategoryTestOffset.empty()) && Rf_isNull(offsetExpr))
    Rf_error("predict: %s", bartcore_bridge::categoryOffsetRequiredMessage);

  // a sparse test set replays resident, off the view the container parses to;
  // the parse owns buffers, so the unwind-protected scope frees them on the
  // error jump
  if (testSourceIsSparse(xTestExpr))
    return unwindProtect([&, parsed = ParsedTestContainer{}]() mutable -> SEXP {
      parseTestSource(parsed, xTestExpr, shape.numPredictors,
                      sampler.data().types.data());
      validateTestContainerAgainstStore(sampler.data(), parsed.view);
      refuseSparseLeafCovariate(shape, parsed.view);
      return predictFromSource(sampler, shape, parsed.view, offsetExpr,
                               numThreads);
    });

  size_t numTestObservations =
    validatePredictorMatrix(sampler, xTestExpr, "predict");
  return predictFromSource(
    sampler, shape,
    bartcore::densePredictorSource(REAL(xTestExpr), numTestObservations,
                                   shape.numPredictors),
    offsetExpr, numThreads);
}

// The allocation/replay tail of bartcore_predictPerForest. It cannot reuse
// predictFromSource: the forest margin changes the result's dim vector, and
// there is no offset to add. An amplitude coupling's location is
// shift + sum_f (B_f a_f) * (scale * f_f), so the response transform AND the
// offset both belong to the combination, never to one forest's own total.
//
// The result is numTestObservations x numForests x numSamples (x numChains) -
// the layout the run's own per-forest channel carries, with numSamples the
// saved capacity, or 1 off keepTrees, where the live trees replay instead.
static SEXP predictPerForestFromSource(bartcore::SamplerBase& sampler,
                                       const bartcore::SamplerShape& shape,
                                       const bartcore::PredictorSource& source,
                                       size_t numThreads) {
  size_t numTestObservations = source.numRows;
  if (numTestObservations == 0)
    Rf_error("predictForest()/$predictForests(): requires rows");

  refuseEmptyTreeStore(sampler, "predictForest()/$predictForests()");

  size_t capacity = shape.savedTreeCapacity;
  size_t numSamples = capacity > 0 ? shape.numSavedDraws : 1;

  int dims[4];
  int numDims = 0;
  dims[numDims++] = static_cast<int>(numTestObservations);
  dims[numDims++] = static_cast<int>(shape.numForests);
  dims[numDims++] = static_cast<int>(numSamples);
  if (shape.numChains > 1) dims[numDims++] = static_cast<int>(shape.numChains);
  R_xlen_t total = 1;
  for (int d = 0; d < numDims; ++d) total *= dims[d];
  SEXP resultExpr = PROTECT(Rf_allocVector(REALSXP, total));
  SEXP dimExpr = Rf_allocVector(INTSXP, numDims);
  for (int d = 0; d < numDims; ++d) INTEGER(dimExpr)[d] = dims[d];
  Rf_setAttrib(resultExpr, R_DimSymbol, dimExpr);

  sampler.predictPerForest(source, numTestObservations, numThreads,
                           REAL(resultExpr));
  UNPROTECT(1);
  return resultExpr;
}

// Each forest's own RAW fits for new data, on the forests' INTERNAL scale and
// without any offset - the off-sample twin of bartcore_getForestFits. Gated on
// forestReportingIsDefined, the same predicate the run's forestFits channel
// exists under, so an ordinary single-forest sampler and a multinomial one are
// both refused: the latter's raw per-category fits ARE defined, but its
// reported quantity is a softmax probability and its off-sample surface is
// bartcore_predict, which reports that. Sparse test sources replay resident,
// exactly as they do there.
SEXP bartcore_predictPerForest(SEXP ptrExpr, SEXP xTestExpr, SEXP offsetExpr,
                               SEXP nThreadsExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  bartcore::SamplerBase& sampler(*holder.sampler);
  bartcore::SamplerShape shape = sampler.shape();

  size_t numThreads = static_cast<size_t>(
    rc_getInt(nThreadsExpr, "number of threads", RC_LENGTH | RC_EQ,
              rc_asRLength(1), RC_VALUE | RC_GEQ, 1, RC_NA | RC_NO, RC_END));

  if (!shape.forestReportingIsDefined)
    Rf_error("predictForest()/$predictForests(): this sampler reports no "
             "per-forest "
             "fits; only a coupling that composes its forests through scalar "
             "amplitude glue carries them");
  // A per-forest raw fit takes no offset: an offset shifts the COMBINATION,
  // exactly as the response transform's shift does, and neither is any one
  // forest's. Refused rather than ignored, so a caller who means to shift the
  // recombination is told where the shift belongs.
  if (!Rf_isNull(offsetExpr))
    Rf_error("predictForest()/$predictForests(): a per-forest fit takes no "
             "offset, "
             "which shifts the recombination rather than any one forest's own "
             "total; add it there instead");

  if (testSourceIsSparse(xTestExpr))
    return unwindProtect([&, parsed = ParsedTestContainer{}]() mutable -> SEXP {
      parseTestSource(parsed, xTestExpr, shape.numPredictors,
                      sampler.data().types.data());
      validateTestContainerAgainstStore(sampler.data(), parsed.view);
      refuseSparseLeafCovariate(shape, parsed.view);
      return predictPerForestFromSource(sampler, shape, parsed.view,
                                        numThreads);
    });

  size_t numTestObservations =
    validatePredictorMatrix(sampler, xTestExpr,
                            "predictForest()/$predictForests()");
  return predictPerForestFromSource(
    sampler, shape,
    bartcore::densePredictorSource(REAL(xTestExpr), numTestObservations,
                                   shape.numPredictors),
    numThreads);
}

// The shape of the last out-of-sample replay's fan-out: list(resolved,
// n.workers, worker), the last a per-slab worker index in the same (chain,
// draw) order the replay's output is laid out in. It exists so a test can prove that a thread
// argument reached the engine and that the partition covers every slab exactly
// once, without measuring time; no R surface reads it, and the numbers it
// reports never change an answer.
SEXP bartcore_lastPredictPartition(void) {
  const bartcore::PredictPartitionChannel& channel = bartcore::predictPartition;
  size_t numSlabs = channel.workerForSlab.size();
  SEXP resultExpr = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(resultExpr, 0,
                 Rf_ScalarInteger(static_cast<int>(channel.resolvedThreads)));
  SET_VECTOR_ELT(resultExpr, 1,
                 Rf_ScalarInteger(static_cast<int>(channel.numWorkers)));
  SEXP workerExpr =
    PROTECT(Rf_allocVector(INTSXP, static_cast<R_xlen_t>(numSlabs)));
  for (size_t i = 0; i < numSlabs; ++i)
    INTEGER(workerExpr)[i] = static_cast<int>(channel.workerForSlab[i]);
  SET_VECTOR_ELT(resultExpr, 2, workerExpr);
  SEXP namesExpr = PROTECT(Rf_allocVector(STRSXP, 3));
  SET_STRING_ELT(namesExpr, 0, Rf_mkChar("resolved"));
  SET_STRING_ELT(namesExpr, 1, Rf_mkChar("n.workers"));
  SET_STRING_ELT(namesExpr, 2, Rf_mkChar("worker"));
  Rf_setAttrib(resultExpr, R_NamesSymbol, namesExpr);
  UNPROTECT(3);
  return resultExpr;
}

// Test-only companion to the above, for the OTHER parallel cutoff: the row
// count the last test-fit routing saw and the workers it resolved. It exists
// so a test can prove that control@testFitParallelCutoff reached the engine,
// the two routing paths being byte-identical and so invisible in the fits. Its
// single-chain contract is the channel's own (chain.hpp).
SEXP bartcore_lastTestFitPartition(void) {
  SEXP resultExpr = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(resultExpr, 0,
                 Rf_ScalarInteger(static_cast<int>(
                   bartcore::testFitPartition.numRows.load(
                     std::memory_order_relaxed))));
  SET_VECTOR_ELT(resultExpr, 1,
                 Rf_ScalarInteger(static_cast<int>(
                   bartcore::testFitPartition.numWorkers.load(
                     std::memory_order_relaxed))));
  SEXP namesExpr = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(namesExpr, 0, Rf_mkChar("n.rows"));
  SET_STRING_ELT(namesExpr, 1, Rf_mkChar("n.workers"));
  Rf_setAttrib(resultExpr, R_NamesSymbol, namesExpr);
  UNPROTECT(2);
  return resultExpr;
}

// Test-only too: which of a sampler's predictor columns took rank-bitmap hot
// storage, the choice control@sparseDensityThreshold makes at build. The two
// layouts propose identically and their fits differ only by floating-point
// reassociation, so nothing else can see the choice; no R surface reads this.
SEXP bartcore_columnStorageIsSparse(SEXP ptrExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  const bartcore::ColumnStore& store = holder.sampler->data();
  size_t p = store.numPredictors;
  SEXP resultExpr = PROTECT(Rf_allocVector(LGLSXP, static_cast<R_xlen_t>(p)));
  for (size_t j = 0; j < p; ++j)
    LOGICAL(resultExpr)[j] = store.columnIsSparse(j) ? TRUE : FALSE;
  UNPROTECT(1);
  return resultExpr;
}

// Test-only companion: replaces the derived traversal cutoff, so a fixture
// small enough to run in a test still fans out and an identity-across-thread-
// counts assertion is not vacuous. 0 restores the derived constant. Returns
// the value it replaced.
SEXP bartcore_setPredictParallelCutoff(SEXP cutoffExpr) {
  size_t previous = bartcore::predictPartition.cutoffOverride;
  bartcore::predictPartition.cutoffOverride = static_cast<size_t>(
    rc_getInt(cutoffExpr, "predict parallel cutoff", RC_LENGTH | RC_EQ,
              rc_asRLength(1), RC_VALUE | RC_GEQ, 0, RC_NA | RC_NO, RC_END));
  return Rf_ScalarInteger(static_cast<int>(previous));
}

// index conversion around bartcore_bridge::getTrees, which describes the
// data.frame produced
SEXP bartcore_getTrees(SEXP ptrExpr, SEXP chainNumsExpr, SEXP sampleNumsExpr,
                       SEXP treeNumsExpr, SEXP currentExpr, SEXP newdataExpr,
                       SEXP trainingDataExpr, SEXP forestExpr) {
  return unwindProtect([&, chainIndices = std::vector<size_t>{},
                        sampleIndices = std::vector<size_t>{},
                        treeIndices = std::vector<size_t>{},
                        parsed = ParsedTestContainer{}]() mutable -> SEXP {
    BartcoreHolder& holder(holderFromExpression(ptrExpr));
    bartcore::SamplerBase& sampler(*holder.sampler);
    bartcore::SamplerShape shape = sampler.shape();

    // forest addressing follows getForestFits: 0-based, unconverted
    size_t forestIndex = static_cast<size_t>(Rf_asInteger(forestExpr));
    if (forestIndex >= shape.numForests)
      Rf_error("$getTrees: forest index out of range");

    bool useLiveTrees = Rf_asLogical(currentExpr) == TRUE;
    bool useSaved = shape.savedTreeCapacity > 0 && !useLiveTrees;

    chainIndices.resize(static_cast<size_t>(Rf_xlength(chainNumsExpr)));
    for (size_t i = 0; i < chainIndices.size(); ++i) {
      int chainNum = INTEGER(chainNumsExpr)[i];
      if (chainNum < 1) Rf_error("$getTrees: chain number out of range");
      chainIndices[i] = static_cast<size_t>(chainNum - 1);
    }
    if (useSaved) {
      // a null sample list is every RECORDED draw, oldest first, as for
      // printTrees: the caller cannot count them, the engine can
      if (Rf_isNull(sampleNumsExpr)) {
        for (size_t i = 0; i < shape.numSavedDraws; ++i)
          sampleIndices.push_back(i);
      } else {
        sampleIndices.resize(static_cast<size_t>(Rf_xlength(sampleNumsExpr)));
        for (size_t i = 0; i < sampleIndices.size(); ++i) {
          int sampleNum = INTEGER(sampleNumsExpr)[i];
          if (sampleNum < 1)
            Rf_error("$getTrees: sample number out of range");
          sampleIndices[i] = static_cast<size_t>(sampleNum - 1);
        }
      }
    }
    treeIndices.resize(static_cast<size_t>(Rf_xlength(treeNumsExpr)));
    for (size_t i = 0; i < treeIndices.size(); ++i) {
      int treeNum = INTEGER(treeNumsExpr)[i];
      if (treeNum < 1) Rf_error("$getTrees: tree number out of range");
      treeIndices[i] = static_cast<size_t>(treeNum - 1);
    }

    // newdata replays through the trees exactly as predict routes it: dense
    // from its own block, sparse from the container's rank bitmaps
    const bartcore::PredictorSource* newdata = NULL;
    size_t newdataNumRows = 0;
    bartcore::PredictorSource newdataView;
    if (testSourceIsSparse(newdataExpr)) {
      parseTestSource(parsed, newdataExpr, shape.numPredictors,
                      sampler.data().types.data());
      validateTestContainerAgainstStore(sampler.data(), parsed.view);
      refuseSparseLeafCovariate(shape, parsed.view);
      newdata = &parsed.view;
      newdataNumRows = parsed.view.numRows;
    } else if (!Rf_isNull(newdataExpr)) {
      newdataNumRows =
        validatePredictorMatrix(sampler, newdataExpr, "$getTrees");
      newdataView = bartcore::densePredictorSource(
        REAL(newdataExpr), newdataNumRows, shape.numPredictors);
      newdata = &newdataView;
    }

    // saved-tree replay reads the current training predictors the R method
    // supplies (data@x); the engine keeps no matrix. A dense matrix serves; a
    // sparse/absent source leaves saved-tree counts unpopulated (a view sampler)
    const double* trainingReplay = NULL;
    size_t trainingReplayNumRows = 0;
    if (useSaved && newdata == NULL && Rf_isReal(trainingDataExpr)) {
      SEXP dims = Rf_getAttrib(trainingDataExpr, R_DimSymbol);
      if (!Rf_isNull(dims) && Rf_xlength(dims) == 2 &&
          static_cast<size_t>(INTEGER(dims)[1]) == shape.numPredictors) {
        trainingReplay = REAL(trainingDataExpr);
        trainingReplayNumRows = static_cast<size_t>(INTEGER(dims)[0]);
      }
    }

    return bartcore_bridge::getTrees(
      sampler, chainIndices.data(), chainIndices.size(), sampleIndices.data(),
      sampleIndices.size(), treeIndices.data(), treeIndices.size(),
      useLiveTrees, newdata, newdataNumRows, trainingReplay,
      trainingReplayNumRows, forestIndex, "$getTrees");
  });
}

SEXP bartcore_printTrees(SEXP ptrExpr, SEXP chainNumsExpr, SEXP sampleNumsExpr,
                         SEXP treeNumsExpr) {
  return unwindProtect([&, chainIndices = std::vector<size_t>{},
                        sampleIndices = std::vector<size_t>{},
                        treeIndices = std::vector<size_t>{}]() mutable -> SEXP {
    BartcoreHolder& holder(holderFromExpression(ptrExpr));
    bartcore::SamplerBase& sampler(*holder.sampler);
    bartcore::SamplerShape shape = sampler.shape();

    size_t capacity = shape.savedTreeCapacity;
    if (capacity > 0) refuseEmptyTreeStore(sampler, "$printTrees");

    if (Rf_isNull(chainNumsExpr)) {
      for (size_t i = 0; i < shape.numChains; ++i) chainIndices.push_back(i);
    } else {
      for (R_xlen_t i = 0; i < Rf_xlength(chainNumsExpr); ++i) {
        int chainNum = INTEGER(chainNumsExpr)[i];
        if (chainNum < 1 || static_cast<size_t>(chainNum) > shape.numChains)
          Rf_error("$printTrees: chain number out of range");
        chainIndices.push_back(static_cast<size_t>(chainNum - 1));
      }
    }
    if (capacity > 0) {
      // sample numbers are DRAWS, oldest first, exactly as getTrees reads them
      size_t numDraws = shape.numSavedDraws;
      if (Rf_isNull(sampleNumsExpr)) {
        for (size_t i = 0; i < numDraws; ++i) sampleIndices.push_back(i);
      } else {
        for (R_xlen_t i = 0; i < Rf_xlength(sampleNumsExpr); ++i) {
          int sampleNum = INTEGER(sampleNumsExpr)[i];
          if (sampleNum < 1 || static_cast<size_t>(sampleNum) > numDraws)
            Rf_error("$printTrees: sample number out of range");
          sampleIndices.push_back(static_cast<size_t>(sampleNum - 1));
        }
      }
    }
    if (Rf_isNull(treeNumsExpr)) {
      for (size_t i = 0; i < shape.numTrees; ++i) treeIndices.push_back(i);
    } else {
      for (R_xlen_t i = 0; i < Rf_xlength(treeNumsExpr); ++i) {
        int treeNum = INTEGER(treeNumsExpr)[i];
        if (treeNum < 1 || static_cast<size_t>(treeNum) > shape.numTrees)
          Rf_error("$printTrees: tree number out of range");
        treeIndices.push_back(static_cast<size_t>(treeNum - 1));
      }
    }

    // forest 0: shape.numTrees, which the tree range check above reads, is
    // forest 0's count on a multi-forest sampler
    sampler.printTrees(chainIndices.data(), chainIndices.size(),
                       sampleIndices.data(), sampleIndices.size(),
                       treeIndices.data(), treeIndices.size(), 0, false);

    return R_NilValue;
  });
}

// resultExpr, when non-null, is a preallocated numeric filled in place rather
// than a fresh allocation, which is what an embedded per-sweep loop relies on.
SEXP bartcore_getLatents(SEXP ptrExpr, SEXP resultExpr) {
  BartcoreHolder& holder(holderFromExpression(ptrExpr));
  if (holder.sampler->latents(0) == NULL) return R_NilValue;

  bartcore::SamplerShape shape = holder.sampler->shape();
  size_t numObservations = shape.numObservations;
  size_t numChains = shape.numChains;

  SEXP result;
  if (!Rf_isNull(resultExpr)) {
    if (!Rf_isReal(resultExpr) ||
        static_cast<size_t>(Rf_xlength(resultExpr)) !=
          numObservations * numChains)
      Rf_error("preallocated latents must be a numeric of length equal to "
               "the number of observations times the number of chains");
    result = PROTECT(resultExpr);
  } else if (numChains == 1) {
    result =
      PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(numObservations)));
  } else {
    result = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(numObservations),
                                    static_cast<int>(numChains)));
  }
  for (size_t c = 0; c < numChains; ++c)
    std::memcpy(REAL(result) + c * numObservations,
                holder.sampler->latents(c), numObservations * sizeof(double));
  UNPROTECT(1);
  return result;
}

// ---- the exported augmentation helpers, dbartsDrawLatents and
// dbartsWorkingResponse: the per-sweep augmentation draws, run under R's own
// stream on a caller's fit rather than inside a sampler. The distributions
// themselves live in bartcore_bridge.

/// The inputs both helpers read off R; the flat forms fill the same struct
/// from their own arguments.
static AugmentationInputs augmentationInputs(SEXP fitExpr, SEXP yExpr,
                                             SEXP weightsExpr, SEXP offsetExpr,
                                             SEXP ordinalThresholdsExpr,
                                             SEXP sigmaExpr,
                                             SEXP shapeExpr, SEXP dfExpr) {
  AugmentationInputs in;
  in.numObservations = static_cast<size_t>(Rf_xlength(fitExpr));
  in.fit = REAL(fitExpr);
  in.y = REAL(yExpr);
  in.weights = Rf_isNull(weightsExpr) ? NULL : REAL(weightsExpr);
  in.offset = Rf_isNull(offsetExpr) ? NULL : REAL(offsetExpr);
  in.ordinalThresholds =
    Rf_isNull(ordinalThresholdsExpr) ? NULL : REAL(ordinalThresholdsExpr);
  in.numOrdinalThresholds = Rf_isNull(ordinalThresholdsExpr)
    ? 0 : static_cast<size_t>(Rf_xlength(ordinalThresholdsExpr));
  in.sigma = Rf_asReal(sigmaExpr);       // a null scalar reads as NA, which
  in.shape = Rf_asReal(shapeExpr);  // only an arm that ignores it
  in.df = Rf_asReal(dfExpr);                  // ever sees
  return in;
}

// The count bound a sampler holds its logistic weights, nbinom counts and a
// fixed shape to, stated for the helpers too: dbartsDrawLatents, whose draws
// cost what a sampler's do, gives that reason, and dbartsWorkingResponse,
// which takes what dbartsDrawLatents takes, is held to its bound. It runs
// ahead of validateResponseSupport, whose reason for the same bound on the
// counts is a histogram only a sampler builds.
static void refuseAugmentationCountsOverCap(
    AugmentationDistribution distribution, const AugmentationInputs& in,
    bool drawing) {
  auto refuse = [drawing](const char* family, const char* what) {
    if (drawing)
      bartcore_bridge::refuseCountOverCap(
        "dbartsDrawLatents", family, what,
        "the time a row's latent takes to draw grows with it");
    bartcore_bridge::refuseCountOverCapAs("dbartsWorkingResponse", family,
                                          what, "dbartsDrawLatents");
  };
  const double* counts =
    distribution == AugmentationDistribution::nbinom ? in.y : NULL;
  for (size_t i = 0; i < in.numObservations; ++i) {
    if (in.weights != NULL && in.weights[i] > bartcore::maximumCount)
      refuse("logistic", "'weights'");
    if (counts != NULL && counts[i] > bartcore::maximumCount)
      refuse("nbinom", "counts");
  }
  if (in.shape > bartcore::maximumCount) refuse("nbinom", "'shape'");
}

// R/augmentation.R has validated every length, every family's applicable
// arguments and the scalars' ranges; the response support is stated HERE, by
// the same function every conduit that swaps a y calls.
SEXP bartcore_drawLatents(SEXP familyExpr, SEXP fitExpr, SEXP yExpr,
                          SEXP weightsExpr, SEXP offsetExpr, SEXP sigmaExpr,
                          SEXP shapeExpr, SEXP ordinalThresholdsExpr,
                          SEXP dfExpr, SEXP widenExpr) {
  AugmentationDistribution distribution =
    augmentationDistribution(CHAR(STRING_ELT(familyExpr, 0)));
  AugmentationInputs in =
    augmentationInputs(fitExpr, yExpr, weightsExpr, offsetExpr,
                       ordinalThresholdsExpr, sigmaExpr, shapeExpr,
                       dfExpr);
  refuseAugmentationCountsOverCap(distribution, in, true);
  validateResponseSupport(supportFamily(distribution),
                          in.numOrdinalThresholds + 1, in.y,
                          in.numObservations, "dbartsDrawLatents");
  // everything that can longjmp runs BEFORE the generator exists, the result
  // vector included, so the draw loop cannot strand it
  SEXP result =
    PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(in.numObservations)));
  bool precision = distributionDrawsPrecision(distribution);
  attachCloseCalls(result,
                   drawAugmentation(distribution, in, Rf_asReal(widenExpr),
                                    REAL(result), "dbartsDrawLatents"));
  setAttribByName(result, "quantity",
                  Rf_mkString(precision ? "precision" : "location"));
  UNPROTECT(1);
  return result;
}

SEXP bartcore_workingResponse(SEXP familyExpr, SEXP latentExpr, SEXP yExpr,
                              SEXP weightsExpr, SEXP offsetExpr,
                              SEXP shapeExpr) {
  AugmentationDistribution distribution =
    augmentationDistribution(CHAR(STRING_ELT(familyExpr, 0)));
  AugmentationInputs in =
    augmentationInputs(latentExpr, yExpr, weightsExpr, offsetExpr, R_NilValue,
                       R_NilValue, shapeExpr, R_NilValue);
  refuseAugmentationCountsOverCap(distribution, in, false);
  // the ordinal working response is the latent less the offset, so y never
  // enters it and there is no category count here to state its support against
  if (distribution != AugmentationDistribution::ordinal)
    validateResponseSupport(supportFamily(distribution), 0, in.y,
                            in.numObservations, "dbartsWorkingResponse");
  SEXP result =
    PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(in.numObservations)));
  computeWorkingResponse(distribution, in, REAL(latentExpr), REAL(result));
  UNPROTECT(1);
  return result;
}

} // extern "C"

namespace bartcore_bridge {

// ---- the augmentation cores, reached by the R helpers
// dbartsDrawLatents/dbartsWorkingResponse above; the flat C header carries no
// augmentation entry. The Polya-Gamma draws are the samplers' own per-row rule;
// the other distributions are RESTATED here rather than shared with the
// response models, which run against a different generator.

// Every dispatch below names every AugmentationDistribution enumerator and
// carries no default arm, which makes an unhandled distribution a -Wswitch
// warning; this assertion is what makes it a build FAILURE, and its message
// names the arms to add. Update it only together with those arms.
static_assert(bartcore_bridge::numAugmentationDistributions == 6,
              "a distribution was added to AugmentationDistribution: "
              "augmentationDistribution, supportFamily, "
              "distributionDrawsPrecision, distributionDrawsPolyaGamma, "
              "drawAugmentationDistributions and computeWorkingResponse each "
              "need an arm for it");

AugmentationDistribution augmentationDistribution(const char* name) {
  using AL = AugmentationDistribution;
  if (std::strcmp(name, "probit") == 0) return AL::probit;
  if (std::strcmp(name, "logistic") == 0) return AL::logistic;
  if (std::strcmp(name, "ordinal") == 0) return AL::ordinal;
  if (std::strcmp(name, "aft") == 0) return AL::aft;
  if (std::strcmp(name, "nbinom") == 0) return AL::nbinom;
  if (std::strcmp(name, "student") != 0)
    Rf_error("unrecognized augmentation family \"%s\"", name);
  return AL::studentT;
}

bartcore::ResponseFamily supportFamily(AugmentationDistribution distribution) {
  using AL = AugmentationDistribution;
  using RF = bartcore::ResponseFamily;
  switch (distribution) {
  case AL::probit: return RF::probit;
  case AL::logistic: return RF::logistic;
  case AL::ordinal: return RF::ordinal;
  case AL::aft: return RF::aft;
  case AL::nbinom: return RF::nbinom;
  // a Student-t response is unconstrained, which is the gaussian arm; the
  // aft arm would state the same nothing, so the choice is documentary
  case AL::studentT: return RF::gaussian;
  }
  return RF::gaussian; // unreached: the switch above is total
}

bool distributionDrawsPrecision(AugmentationDistribution distribution) {
  using AL = AugmentationDistribution;
  switch (distribution) {
  case AL::logistic:
  case AL::nbinom:
  case AL::studentT:
    return true;
  case AL::probit:
  case AL::ordinal:
  case AL::aft:
    return false;
  }
  return false; // unreached: the switch above is total
}

bool distributionDrawsPolyaGamma(AugmentationDistribution distribution) {
  using AL = AugmentationDistribution;
  switch (distribution) {
  case AL::logistic:
  case AL::nbinom:
    return true;
  case AL::probit:
  case AL::ordinal:
  case AL::aft:
  case AL::studentT:
    return false;
  }
  return false; // unreached: the switch above is total
}

/// A per-call generator, held BY an unwindProtect closure: its cleanup runs
/// this deleter on a longjmp as well as on the normal return, where a bare
/// local's destructor would not. Never cached.
struct CallRngDeleter {
  void operator()(ext_rng* rng) const { ext_rng_destroy(rng); }
};
typedef std::unique_ptr<ext_rng, CallRngDeleter> CallRng;

/// One draw per observation, each from the distribution its engine site draws
/// (ProbitResponse::refreshLatents, OrdinalResponse::drawLatents,
/// AFTResponse::refreshLatents, LogisticResponse::refreshLatents,
/// NBResponse::drawOmega, TResponse::refreshLatents), NaN fallbacks included.
/// The Polya-Gamma rows are drawn by \p rows, which polls for an interrupt as
/// it goes; false when one stopped the draws.
static bool drawAugmentationDistributions(ext_rng* rng,
                                          bartcore::PolyaGammaRows& rows,
                                          AugmentationDistribution distribution,
                                          const AugmentationInputs& in,
                                          double* result) {
  using AL = AugmentationDistribution;
  const std::function<bool()> interrupted = userInterrupted;
  bartcore::RefreshPoll poll;
  poll.set(&interrupted);
  for (size_t i = 0; i < in.numObservations; ++i) {
    double psi = in.fit[i] + (in.offset != NULL ? in.offset[i] : 0.0);
    // the switch names every enumerator and carries no default arm, so a
    // distribution added without one must fail the build rather than go
    // undrawn
    switch (distribution) {
    case AL::probit: {
      double sign = 2.0 * in.y[i] - 1.0;
      double z = sign *
        ext_rng_simulateLowerTruncatedNormalScale1(rng, sign * psi, 0.0);
      result[i] = !std::isnan(z) ? z : sign * DBL_EPSILON;
      break;
    }
    case AL::ordinal: {
      // category k lies in (ordinalThresholds[k - 2],
      // ordinalThresholds[k - 1]], the boundary categories one-sided;
      // numOrdinalThresholds is K - 1
      int k = static_cast<int>(std::lround(in.y[i]));
      if (k <= 1) {
        double z = ext_rng_simulateUpperTruncatedNormalScale1(
          rng, psi, in.ordinalThresholds[0]);
        result[i] = !std::isnan(z) ? z : -DBL_EPSILON;
      } else if (static_cast<size_t>(k) > in.numOrdinalThresholds) {
        double bound = in.ordinalThresholds[in.numOrdinalThresholds - 1];
        double z = ext_rng_simulateLowerTruncatedNormalScale1(rng, psi, bound);
        result[i] = !std::isnan(z) ? z : std::max(bound, DBL_EPSILON);
      } else {
        double lower = in.ordinalThresholds[k - 2];
        double upper = in.ordinalThresholds[k - 1];
        double z = ext_rng_simulateTruncatedNormalScale1(rng, psi, lower, upper);
        result[i] = !std::isnan(z) ? z : 0.5 * (lower + upper);
      }
      break;
    }
    case AL::aft: { // the imputed log survival time of a row censored at y
      double draw =
        ext_rng_simulateLowerTruncatedNormal(rng, psi, in.sigma, in.y[i]);
      result[i] = !std::isnan(draw) ? draw : in.y[i];
      break;
    }
    case AL::logistic: // at weight 0, PG(0, psi) is the empty sum, 0
      if (!rows.drawFresh(in.weights != NULL ? in.weights[i] : 1.0, psi, rng,
                          poll, result[i]))
        return false;
      break;
    case AL::nbinom: // fit + offset is the log mean; the draw reads log-odds
      if (!rows.drawFresh(in.y[i] + in.shape, psi - std::log(in.shape), rng,
                          poll, result[i]))
        return false;
      break;
    case AL::studentT: { // the Student-t scale mixer
      double residual = in.y[i] - psi;
      result[i] = ext_rng_simulateGamma(
        rng, 0.5 * (in.df + 1.0),
        2.0 / (in.df + residual * residual / (in.sigma * in.sigma)));
      break;
    }
    }
  }
  return true;
}

std::uint64_t drawAugmentation(AugmentationDistribution distribution,
                               const AugmentationInputs& in, double widen,
                               double* result, const char* caller) {
  const bool ownStream = distributionDrawsPolyaGamma(distribution);
  std::uint64_t closeCalls = 0;
  // the caller has already allocated result, and the generator is made in the
  // body, not the capture: unwindProtect allocates before it runs the body. A
  // generator of the call's own leaves R's stream written back ahead of the
  // draws, whose interrupt checks can run R code
  GetRNGstate();
  const std::uint_least32_t seed = ownStream ? drawTwisterSeed() : 0;
  if (ownStream) PutRNGstate();
  unwindProtect([&, rng = CallRng{}]() mutable -> SEXP {
    rng.reset(ownStream
                ? ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL)
                : ext_rng_createDefault(true));
    if (rng == nullptr ||
        (ownStream && ext_rng_setSeed(rng.get(), seed) != 0)) {
      if (!ownStream) PutRNGstate();
      Rf_error("%s: could not create a random number generator", caller);
    }
    bool finished;
    {
      // out of scope before the raise below, which jumps
      bartcore::PolyaGammaRows rows;
      rows.setTestSettings(bartcore::LatentTestSettings{.widen = widen});
      finished = drawAugmentationDistributions(rng.get(), rows, distribution,
                                               in, result);
      closeCalls = rows.counts().closeCalls;
    }
    if (!ownStream) PutRNGstate();
    if (!finished) raiseInterrupt();
    return R_NilValue;
  });
  return closeCalls;
}

void computeWorkingResponse(AugmentationDistribution distribution,
                            const AugmentationInputs& in, const double* latent,
                            double* result) {
  using AL = AugmentationDistribution;
  for (size_t i = 0; i < in.numObservations; ++i) {
    // the location distributions' working response IS the drawn latent; the
    // switch names every enumerator and carries no default arm, so a
    // distribution added without one must fail the build rather than take that
    // reading silently
    double value = latent[i];
    switch (distribution) {
    case AL::logistic: {
      // at weight 0 the kappa is 0 and so is the latent as drawn: the value is
      // the quotient's at any positive latent
      double weight = in.weights != NULL ? in.weights[i] : 1.0;
      value = weight == 0.0 ? 0.0 : weight * (in.y[i] - 0.5) / latent[i];
      break;
    }
    case AL::nbinom: // back on the log-mean scale the fit is reported on
      value = 0.5 * (in.y[i] - in.shape) / latent[i] +
        std::log(in.shape);
      break;
    case AL::studentT: // the mixer's working response is y itself
      value = in.y[i];
      break;
    case AL::probit:
    case AL::ordinal:
    case AL::aft:
      break;
    }
    result[i] = value - (in.offset != NULL ? in.offset[i] : 0.0);
  }
}

// Provenance stamp for the on-disk layout storeState/setState exchange.
//
// Registry rule for evolving the format: block names are APPEND-ONLY and a
// shipped name's on-disk encoding is FROZEN. A new capability adds a NEW
// optional block name; setState reads blocks by name (rc_getListElement),
// defaults an absent OPTIONAL block, and refuses - naming the block - only
// when a REQUIRED (or config-conditionally-required) block is missing. So an
// ADDITIVE block addition does NOT bump the version (an old reader ignores
// the unknown name; a new reader defaults it), and MUST NOT bump
// minReadableStateFormatVersion. Only a non-additive change to an existing
// block's encoding - one that cannot be expressed as a new name - bumps
// both. RENAMING a block is such a change, and a silent one: the reader
// would find the old name absent and default an OPTIONAL block rather than
// error, leaving the amplitudes at their construction values.
//
// No serialized format has ever shipped, so both numbers hold at 1 through
// every change made before the first release, additive or not. After that
// release an additive block append still leaves both unchanged; a
// non-additive change to an existing block still bumps both.
//
// The rule is stated over block names but governs the TOP-LEVEL ATTRIBUTES the
// same way and for the same reason: they are read by name too, and a reader
// ignores one it does not know. "missing.columns" is such an addition - a
// state written before it carries none, and setState then behaves as it did
// before the attribute existed. Making one REQUIRED behind a floor bump
// would buy no compatibility and orphan in-flight states for nothing.
static const int stateFormatVersion = 1;

// The oldest ENCODING this reader still understands: additive block additions
// leave it here; only a non-additive encoding change raises it. Held at 1
// alongside stateFormatVersion until the first release. A state with no
// version attribute reads as 0 and is refused at the floor.
static const int minReadableStateFormatVersion = 1;

SEXP storeState(bartcore::SamplerBase& sampler) {
  bartcore::SamplerStateData state;
  sampler.getState(state);

  size_t numChains = state.chains.size();
  size_t numObservations = sampler.shape().numObservations;

  // per-forest tree channels (a length-1 list off BCF); a drawn k rides here
  // too. A state holds no prior parameter: the leaf scale, which an earlier
  // writer added after k, is no longer written, and the readers ignore it.
  enum {
    FSLOT_TREE_VARS = 0, FSLOT_TREE_VALUES, FSLOT_TREE_SIZES, FSLOT_TREE_FLAGS,
    FSLOT_TREE_PARAMS, FSLOT_TREE_MASKS,
    FSLOT_SAVED_VARS, FSLOT_SAVED_VALUES, FSLOT_SAVED_SIZES, FSLOT_SAVED_FLAGS,
    FSLOT_SAVED_PARAMS, FSLOT_SAVED_MASKS,
    FSLOT_K, FSLOT_LEAF_COVARIATE_CENTER,
    FSLOT_LEAF_COVARIATE_SCALE, FSLOT_LEAF_LENGTHSCALES, FSLOT_COUNT
  };
  static const char* forestSlotNames[FSLOT_COUNT] = {
    "tree.vars", "tree.values", "tree.sizes", "tree.flags", "tree.params",
    "tree.masks",
    "saved.vars", "saved.values", "saved.sizes", "saved.flags",
    "saved.params", "saved.masks",
    "k",
    "leaf.covariate.center", "leaf.covariate.scale", "leaf.lengthscales"
  };
  // the leaf.covariate.* and leaf.lengthscales blocks are a linear or gp
  // leaf's standardization constants and kernel lengthscales, NULL on every
  // other leaf, likewise appended and read as OPTIONAL. A scale of NA is a
  // column without spread: the leaf divides by 1 there.

  // append-only slot registry: new blocks go before SLOT_COUNT and do NOT bump
  // the format version (an old state simply lacks the name and decodes as
  // empty). The variance.* block is the heteroscedastic variance forest's
  // flattened trees.
  enum {
    SLOT_FORESTS = 0, SLOT_SIGMA, SLOT_FIT_SCALE, SLOT_LATENTS,
    SLOT_DART_PROBABILITIES, SLOT_DART_ALPHA, SLOT_DART_UPDATES_SKIPPED,
    SLOT_RNG_STATE, SLOT_GLUE, SLOT_RESID_DF, SLOT_THRESHOLDS, SLOT_SHAPE,
    SLOT_VARIANCE_VARS, SLOT_VARIANCE_VALUES, SLOT_VARIANCE_SIZES,
    SLOT_VARIANCE_FLAGS, SLOT_VARIANCE_MASKS,
    SLOT_VARIANCE_SAVED_VARS, SLOT_VARIANCE_SAVED_VALUES,
    SLOT_VARIANCE_SAVED_SIZES, SLOT_VARIANCE_SAVED_FLAGS,
    SLOT_VARIANCE_SAVED_MASKS,
    SLOT_LATENTS_CHANGED, SLOT_MARKED_ROWS,
    SLOT_COUNT
  };
  static const char* slotNames[SLOT_COUNT] = {
    "forests", "sigma", "fit.scale",
    "latents",
    "dart.probabilities", "dart.alpha", "dart.updates.skipped",
    "rng.state", "glue", "resid.df", "thresholds", "shape",
    "variance.vars", "variance.values", "variance.sizes", "variance.flags",
    "variance.masks",
    "variance.saved.vars", "variance.saved.values", "variance.saved.sizes",
    "variance.saved.flags", "variance.saved.masks",
    "latents.changed", "marked.rows"
  };

  SEXP resultExpr =
    PROTECT(Rf_allocVector(VECSXP, static_cast<R_xlen_t>(numChains)));
  SEXP slotNamesExpr = PROTECT(Rf_allocVector(STRSXP, SLOT_COUNT));
  for (int slot = 0; slot < SLOT_COUNT; ++slot)
    SET_STRING_ELT(slotNamesExpr, slot, Rf_mkChar(slotNames[slot]));
  SEXP forestSlotNamesExpr = PROTECT(Rf_allocVector(STRSXP, FSLOT_COUNT));
  for (int slot = 0; slot < FSLOT_COUNT; ++slot)
    SET_STRING_ELT(forestSlotNamesExpr, slot, Rf_mkChar(forestSlotNames[slot]));

  for (size_t c = 0; c < numChains; ++c) {
    const bartcore::ChainStateData& chainState(state.chains[c]);
    SEXP chainExpr = PROTECT(Rf_allocVector(VECSXP, SLOT_COUNT));
    Rf_setAttrib(chainExpr, R_NamesSymbol, slotNamesExpr);

    size_t numForests = chainState.forests.size();
    SEXP forestsExpr =
      PROTECT(Rf_allocVector(VECSXP, static_cast<R_xlen_t>(numForests)));
    for (size_t f = 0; f < numForests; ++f) {
      const bartcore::ForestStateData& fs(chainState.forests[f]);
      SEXP forestExpr = PROTECT(Rf_allocVector(VECSXP, FSLOT_COUNT));
      Rf_setAttrib(forestExpr, R_NamesSymbol, forestSlotNamesExpr);

      storeFlatTrees(forestExpr, FSLOT_TREE_VARS, FSLOT_TREE_VALUES,
                     FSLOT_TREE_SIZES, FSLOT_TREE_FLAGS, fs.trees);
      if (!fs.treeParams.empty())
        storeTreeParams(forestExpr, FSLOT_TREE_PARAMS, fs.treeParams);
      if (!fs.treeMasks.empty())
        storeTreeMasks(forestExpr, FSLOT_TREE_MASKS, fs.treeMasks);
      if (!fs.savedTrees.empty()) {
        storeFlatTrees(forestExpr, FSLOT_SAVED_VARS, FSLOT_SAVED_VALUES,
                       FSLOT_SAVED_SIZES, FSLOT_SAVED_FLAGS, fs.savedTrees);
        if (!fs.savedTreeParams.empty())
          storeTreeParams(forestExpr, FSLOT_SAVED_PARAMS, fs.savedTreeParams);
        if (!fs.savedTreeMasks.empty())
          storeTreeMasks(forestExpr, FSLOT_SAVED_MASKS, fs.savedTreeMasks);
      }
      // k, sigma, the df, the shape and the DART concentration are written
      // only where drawn; the engine marks a fixed one NaN
      if (!std::isnan(fs.k))
        SET_VECTOR_ELT(forestExpr, FSLOT_K, Rf_ScalarReal(fs.k));
      const std::vector<double>* calibration[] = {
        &fs.leafCovariateCenters, &fs.leafCovariateScales, &fs.leafLengthscales
      };
      for (int j = 0; j < 3; ++j) {
        if (calibration[j]->empty()) continue;
        SEXP valuesExpr = PROTECT(Rf_allocVector(
          REALSXP, static_cast<R_xlen_t>(calibration[j]->size())));
        std::memcpy(REAL(valuesExpr), calibration[j]->data(),
                    calibration[j]->size() * sizeof(double));
        // the engine's mark for a column without spread, as R's missing value
        if (calibration[j] == &fs.leafCovariateScales)
          for (R_xlen_t i = 0; i < Rf_xlength(valuesExpr); ++i)
            if (ISNAN(REAL(valuesExpr)[i])) REAL(valuesExpr)[i] = NA_REAL;
        SET_VECTOR_ELT(forestExpr, FSLOT_LEAF_COVARIATE_CENTER + j, valuesExpr);
        UNPROTECT(1);
      }
      SET_VECTOR_ELT(forestsExpr, static_cast<R_xlen_t>(f), forestExpr);
      UNPROTECT(1);
    }
    SET_VECTOR_ELT(chainExpr, SLOT_FORESTS, forestsExpr);
    UNPROTECT(1);

    // heteroscedastic variance forest: its flattened LIVE trees ride four
    // chain-level slots and its SAVED (keepTrees) buffer four more, each with a
    // pooled-categorical mask channel - a scale leaf carries no leaf params,
    // but nothing confines a variance tree to narrow columns. Empty off a
    // variance forest, so the slots stay R_NilValue.
    if (!chainState.varianceTrees.empty()) {
      storeFlatTrees(chainExpr, SLOT_VARIANCE_VARS, SLOT_VARIANCE_VALUES,
                     SLOT_VARIANCE_SIZES, SLOT_VARIANCE_FLAGS,
                     chainState.varianceTrees);
      if (!chainState.varianceTreeMasks.empty())
        storeTreeMasks(chainExpr, SLOT_VARIANCE_MASKS,
                       chainState.varianceTreeMasks);
    }
    if (!chainState.savedVarianceTrees.empty()) {
      storeFlatTrees(chainExpr, SLOT_VARIANCE_SAVED_VARS,
                     SLOT_VARIANCE_SAVED_VALUES, SLOT_VARIANCE_SAVED_SIZES,
                     SLOT_VARIANCE_SAVED_FLAGS,
                     chainState.savedVarianceTrees);
      if (!chainState.savedVarianceTreeMasks.empty())
        storeTreeMasks(chainExpr, SLOT_VARIANCE_SAVED_MASKS,
                       chainState.savedVarianceTreeMasks);
    }

    if (!std::isnan(chainState.sigma))
      SET_VECTOR_ELT(chainExpr, SLOT_SIGMA, Rf_ScalarReal(chainState.sigma));

    SET_VECTOR_ELT(chainExpr, SLOT_FIT_SCALE, Rf_allocVector(REALSXP, 2));
    REAL(VECTOR_ELT(chainExpr, SLOT_FIT_SCALE))[0] = chainState.fitMin;
    REAL(VECTOR_ELT(chainExpr, SLOT_FIT_SCALE))[1] = chainState.fitMax;

    if (!chainState.latents.empty()) {
      SET_VECTOR_ELT(chainExpr, SLOT_LATENTS,
                     Rf_allocVector(REALSXP, static_cast<R_xlen_t>(
                                               numObservations)));
      std::memcpy(REAL(VECTOR_ELT(chainExpr, SLOT_LATENTS)),
                  chainState.latents.data(),
                  numObservations * sizeof(double));
    }
    // a logistic or nbinom chain's alone, once it has drawn its latents
    if (chainState.latentHistory != bartcore::LatentHistory::undrawn)
      SET_VECTOR_ELT(chainExpr, SLOT_LATENTS_CHANGED,
                     Rf_ScalarLogical(chainState.latentHistory ==
                                      bartcore::LatentHistory::changed));
    // 1-based, and absent where no row is marked
    if (!chainState.markedRows.empty()) {
      SET_VECTOR_ELT(chainExpr, SLOT_MARKED_ROWS,
                     Rf_allocVector(INTSXP, static_cast<R_xlen_t>(
                                      chainState.markedRows.size())));
      int* markedRows = INTEGER(VECTOR_ELT(chainExpr, SLOT_MARKED_ROWS));
      for (size_t i = 0; i < chainState.markedRows.size(); ++i)
        markedRows[i] = static_cast<int>(chainState.markedRows[i] + 1);
    }

    if (!chainState.dartProbabilities.empty()) {
      SET_VECTOR_ELT(chainExpr, SLOT_DART_PROBABILITIES,
                     Rf_allocVector(REALSXP, static_cast<R_xlen_t>(
                                      chainState.dartProbabilities.size())));
      std::memcpy(REAL(VECTOR_ELT(chainExpr, SLOT_DART_PROBABILITIES)),
                  chainState.dartProbabilities.data(),
                  chainState.dartProbabilities.size() * sizeof(double));
      if (!std::isnan(chainState.dartAlpha))
        SET_VECTOR_ELT(chainExpr, SLOT_DART_ALPHA,
                       Rf_ScalarReal(chainState.dartAlpha));
      SET_VECTOR_ELT(chainExpr, SLOT_DART_UPDATES_SKIPPED,
                     Rf_ScalarInteger(static_cast<int>(
                       chainState.dartNumUpdatesSkipped)));
    }

    SET_VECTOR_ELT(chainExpr, SLOT_RNG_STATE,
                   Rf_allocVector(INTSXP, static_cast<R_xlen_t>(
                                    chainState.rngState.size() / sizeof(int))));
    std::memcpy(INTEGER(VECTOR_ELT(chainExpr, SLOT_RNG_STATE)),
                chainState.rngState.data(), chainState.rngState.size());

    // the amplitude glue, SELF-DESCRIBING because the vector is ragged:
    // [K, q_1..q_K, sum q_f amplitudes, K prior variances]. A total is not a
    // layout - q = (1, 3) and q = (2, 2) carry four amplitudes each - so the
    // widths travel with the values, and both readers reconstruct the layout
    // from them rather than from a length.
    if (chainState.hasAmplitudes) {
      size_t numForests = chainState.amplitudeWidths.size();
      size_t numAmplitudes = chainState.amplitudes.size();
      SET_VECTOR_ELT(chainExpr, SLOT_GLUE,
                     Rf_allocVector(REALSXP, static_cast<R_xlen_t>(
                       1 + 2 * numForests + numAmplitudes)));
      double* glue = REAL(VECTOR_ELT(chainExpr, SLOT_GLUE));
      glue[0] = static_cast<double>(numForests);
      for (size_t f = 0; f < numForests; ++f)
        glue[1 + f] = static_cast<double>(chainState.amplitudeWidths[f]);
      for (size_t j = 0; j < numAmplitudes; ++j)
        glue[1 + numForests + j] = chainState.amplitudes[j];
      for (size_t f = 0; f < numForests; ++f)
        glue[1 + numForests + numAmplitudes + f] =
          chainState.amplitudeVariances[f];
    }

    // the t-only residual df where drawn; lambda already rode the latents
    // slot above. Any other chain carries NaN and writes no block.
    if (std::isfinite(chainState.residualDf))
      SET_VECTOR_ELT(chainExpr, SLOT_RESID_DF,
                     Rf_ScalarReal(chainState.residualDf));

    // the ordinal-only length-(K-1) threshold vector; z already rode the latents
    // slot above. A non-ordinal chain leaves it empty and writes no block, so
    // old and other-family states omit the slot.
    if (!chainState.ordinalThresholds.empty()) {
      SET_VECTOR_ELT(chainExpr, SLOT_THRESHOLDS,
                     Rf_allocVector(REALSXP, static_cast<R_xlen_t>(
                                      chainState.ordinalThresholds.size())));
      std::memcpy(REAL(VECTOR_ELT(chainExpr, SLOT_THRESHOLDS)),
                  chainState.ordinalThresholds.data(),
                  chainState.ordinalThresholds.size() * sizeof(double));
    }

    // the nbinom-only shape r where drawn; omega already rode the latents
    // slot above. Any other chain carries NaN and writes no block.
    if (std::isfinite(chainState.shape))
      SET_VECTOR_ELT(chainExpr, SLOT_SHAPE,
                     Rf_ScalarReal(chainState.shape));

    SET_VECTOR_ELT(resultExpr, static_cast<R_xlen_t>(c), chainExpr);
    UNPROTECT(1);
  }

  SEXP cutPointsExpr = PROTECT(Rf_allocVector(
    VECSXP, static_cast<R_xlen_t>(state.cutPoints.size())));
  for (size_t j = 0; j < state.cutPoints.size(); ++j) {
    if (state.cutPoints[j].empty()) continue;  // categorical column
    SET_VECTOR_ELT(cutPointsExpr, static_cast<R_xlen_t>(j),
                   Rf_allocVector(REALSXP, static_cast<R_xlen_t>(
                                             state.cutPoints[j].size())));
    std::memcpy(REAL(VECTOR_ELT(cutPointsExpr, static_cast<R_xlen_t>(j))),
                state.cutPoints[j].data(),
                state.cutPoints[j].size() * sizeof(double));
  }
  setAttribByName(resultExpr, "cutPoints", cutPointsExpr);
  // the grid's weights, one entry per column and NULL where the cut points are
  // equally likely; absent where no column is weighted. An additive attribute
  // under the registry rule: a state without it installs unweighted grids
  if (!state.cutMass.empty()) {
    SEXP cutMassExpr = PROTECT(Rf_allocVector(
      VECSXP, static_cast<R_xlen_t>(state.cutMass.size())));
    for (size_t j = 0; j < state.cutMass.size(); ++j) {
      if (state.cutMass[j].empty()) continue;
      SEXP massExpr = Rf_allocVector(
        REALSXP, static_cast<R_xlen_t>(state.cutMass[j].size()));
      SET_VECTOR_ELT(cutMassExpr, static_cast<R_xlen_t>(j), massExpr);
      std::memcpy(REAL(massExpr), state.cutMass[j].data(),
                  state.cutMass[j].size() * sizeof(double));
    }
    setAttribByName(resultExpr, "cutMass", cutMassExpr);
    UNPROTECT(1);
  }
  setAttribByName(resultExpr, "currentSampleNum",
                  Rf_ScalarInteger(static_cast<int>(state.currentSampleNum)));
  // the cursor alone does not say how much of the ring is real; both travel
  setAttribByName(resultExpr, "recordedDraws",
                  Rf_ScalarInteger(static_cast<int>(state.recordedDraws)));
  setAttribByName(resultExpr, "formatVersion",
                  Rf_ScalarInteger(stateFormatVersion));
  // which columns could hold a missing value, always written: the store's
  // flags and not its content, FALSE throughout on a sampler that has seen
  // none, so that an absent record alone means not known. An install draws
  // the directions of the columns it lacks (Sampler::setState)
  SEXP missingColumnsExpr = PROTECT(Rf_allocVector(
    LGLSXP, static_cast<R_xlen_t>(state.missingColumns.size())));
  for (size_t j = 0; j < state.missingColumns.size(); ++j)
    LOGICAL(missingColumnsExpr)[j] = state.missingColumns[j] != 0;
  Rf_setAttrib(resultExpr, Rf_install("missing.columns"), missingColumnsExpr);
  UNPROTECT(1);
  setAttribByName(resultExpr, "packageVersion", Rf_mkString(PACKAGE_VERSION));
  SEXP classExpr = PROTECT(Rf_mkString("bartcoreState"));
  Rf_setAttrib(resultExpr, R_ClassSymbol, classExpr);

  UNPROTECT(5);
  return resultExpr;
}

// Reads the self-describing amplitude glue block - [K, q_1..q_K, sum q_f
// amplitudes, K prior variances] - into a chain state; false on anything that
// does not parse as that layout, which each caller reports in its own words.
// The LAYOUT is validated here and the layout's agreement with the live
// sampler at Chain::stateIsValid, because a total is not a layout: q = (1, 3)
// and q = (2, 2) are both four amplitudes, and restoreGlue writes through the
// live offsets.
bool readAmplitudeGlue(SEXP glueExpr, bartcore::ChainStateData& chainState) {
  if (!Rf_isReal(glueExpr) || Rf_xlength(glueExpr) < 1) return false;
  const double* glue = REAL(glueExpr);
  double numForestsValue = glue[0];
  if (!(numForestsValue >= 1.0) ||
      numForestsValue != std::floor(numForestsValue))
    return false;
  size_t numForests = static_cast<size_t>(numForestsValue);
  if (static_cast<size_t>(Rf_xlength(glueExpr)) < 1 + 2 * numForests)
    return false;
  size_t numAmplitudes = 0;
  chainState.amplitudeWidths.resize(numForests);
  for (size_t f = 0; f < numForests; ++f) {
    double width = glue[1 + f];
    if (!(width >= 1.0) || width != std::floor(width)) return false;
    chainState.amplitudeWidths[f] = static_cast<size_t>(width);
    numAmplitudes += chainState.amplitudeWidths[f];
  }
  if (static_cast<size_t>(Rf_xlength(glueExpr)) !=
      1 + 2 * numForests + numAmplitudes)
    return false;
  chainState.hasAmplitudes = true;
  chainState.amplitudes.assign(glue + 1 + numForests,
                               glue + 1 + numForests + numAmplitudes);
  chainState.amplitudeVariances.assign(
    glue + 1 + numForests + numAmplitudes,
    glue + 1 + 2 * numForests + numAmplitudes);
  return true;
}

/// Moves each forest's coefficients in \p chainState's amplitude block to the
/// positions \p levelOrderExpr names: NULL moves nothing; otherwise a list of
/// at most one entry per forest, NULL where the block stays and elsewhere an
/// integer vector whose entry j, from one, is the stored position of the
/// coefficient that goes to position j. False, with the block possibly
/// half-moved, on an order that is not a permutation of its forest's block or
/// on a state with no block to move.
static bool reorderAmplitudes(SEXP levelOrderExpr,
                              bartcore::ChainStateData& chainState) {
  if (Rf_isNull(levelOrderExpr)) return true;
  size_t numForests = chainState.amplitudeWidths.size();
  if (!chainState.hasAmplitudes || !Rf_isNewList(levelOrderExpr) ||
      static_cast<size_t>(Rf_xlength(levelOrderExpr)) > numForests)
    return false;
  std::vector<double> stored;
  std::vector<unsigned char> taken;
  size_t offset = 0;
  for (size_t f = 0; f < numForests; ++f) {
    size_t width = chainState.amplitudeWidths[f];
    SEXP orderExpr = f < static_cast<size_t>(Rf_xlength(levelOrderExpr))
      ? VECTOR_ELT(levelOrderExpr, static_cast<R_xlen_t>(f)) : R_NilValue;
    if (!Rf_isNull(orderExpr)) {
      if (!Rf_isInteger(orderExpr) ||
          static_cast<size_t>(Rf_xlength(orderExpr)) != width)
        return false;
      double* block = chainState.amplitudes.data() + offset;
      stored.assign(block, block + width);
      taken.assign(width, 0);
      const int* order = INTEGER(orderExpr);
      for (size_t j = 0; j < width; ++j) {
        if (order[j] < 1 || static_cast<size_t>(order[j]) > width ||
            taken[static_cast<size_t>(order[j] - 1)])
          return false;
        taken[static_cast<size_t>(order[j] - 1)] = 1;
        block[j] = stored[static_cast<size_t>(order[j] - 1)];
      }
    }
    offset += width;
  }
  return true;
}

/// The refusal for a stored cut grid that holds a value twice, naming the
/// column, counted from one, and the value; null where no two neighbors are
/// equal. \p what names the source. No sampler of this version writes such a
/// grid, and on one a stored split's value would name several positions. The
/// buffer is static: the message is raised before the next state is read.
static const char* repeatedCutRefusal(const double* cuts, R_xlen_t numCuts,
                                      size_t column, const char* what) {
  static char message[192];
  for (R_xlen_t k = 1; k < numCuts; ++k)
    if (cuts[k] == cuts[k - 1]) {
      std::snprintf(message, sizeof message,
                    "cut points of column %lu in %s repeat a value (%g): a "
                    "cut grid holds each point once",
                    static_cast<unsigned long>(column + 1), what, cuts[k]);
      return message;
    }
  return NULL;
}

/// Reads a state's "cutMass" attribute into \p state, whose cut points are
/// read: one entry per column, NULL or a column's numCuts + 1 finite values
/// strictly increasing (bartcore::cutMassIsValid). The refusal names the
/// column, counted from one; NULL on success. The buffer is static, as in
/// repeatedCutRefusal.
static const char* readStateCutMass(SEXP cutMassExpr,
                                    bartcore::SamplerStateData& state) {
  static char message[192];
  size_t numPredictors = state.cutPoints.size();
  if (TYPEOF(cutMassExpr) != VECSXP ||
      static_cast<size_t>(Rf_xlength(cutMassExpr)) != numPredictors)
    return "malformed cut weights in bartcore state";
  state.cutMass.assign(numPredictors, std::vector<double>());
  for (size_t j = 0; j < numPredictors; ++j) {
    SEXP massExpr = VECTOR_ELT(cutMassExpr, static_cast<R_xlen_t>(j));
    if (Rf_isNull(massExpr)) continue;
    if (Rf_isReal(massExpr))
      state.cutMass[j].assign(REAL(massExpr),
                              REAL(massExpr) + Rf_xlength(massExpr));
    if (!Rf_isReal(massExpr) || state.cutPoints[j].empty() ||
        !bartcore::cutMassIsValid(state.cutMass[j],
                                  state.cutPoints[j].size())) {
      std::snprintf(message, sizeof message,
                    "cut weights of column %lu in bartcore state are not %lu "
                    "finite values strictly increasing",
                    static_cast<unsigned long>(j + 1),
                    static_cast<unsigned long>(state.cutPoints[j].size() + 1));
      return message;
    }
  }
  return NULL;
}

/// Reads a state's "missing.columns" attribute into \p missingColumns, a
/// byte per entry, left empty where the state carries none. False for a
/// record that is not a logical vector with an entry and no NA: an empty one
/// would read as none. Its length is the engine's to hold to the sampler's
/// columns.
static bool readMissingColumns(SEXP stateExpr,
                               std::vector<std::uint8_t>& missingColumns) {
  SEXP recordExpr = Rf_getAttrib(stateExpr, Rf_install("missing.columns"));
  if (Rf_isNull(recordExpr)) return true;
  R_xlen_t length = Rf_xlength(recordExpr);
  if (TYPEOF(recordExpr) != LGLSXP || length == 0) return false;
  for (R_xlen_t j = 0; j < length; ++j)
    if (LOGICAL(recordExpr)[j] == NA_LOGICAL) return false;
  missingColumns.resize(static_cast<size_t>(length));
  for (R_xlen_t j = 0; j < length; ++j)
    missingColumns[static_cast<size_t>(j)] = LOGICAL(recordExpr)[j] != FALSE;
  return true;
}

/// Reads a chain's "marked.rows" block, 1-based row numbers, into \p rows.
/// False for one that is not an integer vector of rows 1 to \p numRows.
static bool readMarkedRows(SEXP rowsExpr, size_t numRows,
                           std::vector<size_t>& rows) {
  if (!Rf_isInteger(rowsExpr)) return false;
  size_t length = static_cast<size_t>(Rf_xlength(rowsExpr));
  rows.resize(length);
  for (size_t i = 0; i < length; ++i) {
    int row = INTEGER(rowsExpr)[i];
    if (row < 1 || static_cast<size_t>(row) > numRows) return false;
    rows[i] = static_cast<size_t>(row) - 1;
  }
  return true;
}

bool setState(bartcore::SamplerBase& sampler, SEXP stateExpr,
              const double* currentPredictors, bool adoptStoreCapacity,
              bool force, bool* gridDiffers, SEXP levelOrderExpr) {
  *gridDiffers = false;
  bartcore::SamplerShape shape = sampler.shape();
  if (!Rf_inherits(stateExpr, "bartcoreState"))
    Rf_error("'state' must be a bartcore state object");

  SEXP formatVersionExpr =
    PROTECT(Rf_getAttrib(stateExpr, Rf_install("formatVersion")));
  int formatVersion = Rf_isInteger(formatVersionExpr) &&
      Rf_xlength(formatVersionExpr) == 1 ? INTEGER(formatVersionExpr)[0] : 0;
  UNPROTECT(1);
  // An encoding floor, not an equality gate: a newer release's additive blocks
  // are read by name and defaulted when absent, so a state written by any
  // release at or past the floor loads; only a genuinely older, incompatible
  // encoding is refused (registry rule at minReadableStateFormatVersion).
  if (formatVersion < minReadableStateFormatVersion) {
    SEXP packageVersionExpr =
      Rf_getAttrib(stateExpr, Rf_install("packageVersion"));
    const char* packageVersion = Rf_isString(packageVersionExpr) &&
        Rf_xlength(packageVersionExpr) == 1 ?
      CHAR(STRING_ELT(packageVersionExpr, 0)) : "unknown";
    Rf_error("state encoding version %d (written by dbarts %s) predates the "
             "oldest this dbarts (%d) can read; re-fit with this version",
             formatVersion, packageVersion, minReadableStateFormatVersion);
  }

  if (static_cast<size_t>(Rf_xlength(stateExpr)) != shape.numChains)
    Rf_error("'state' length must equal number of chains");

  // Rf_error longjmps past destructors, so parse with an error accumulator,
  // free the C++ state, and error at the end.
  const char* errorMessage = NULL;

  // Block-name refusals: a REQUIRED (or config-conditionally-required) block
  // is named on absence vs malformation. The buffer outlives every break and
  // the final Rf_error below, which longjmps past this frame.
  char blockError[96];
  auto missingBlock = [&blockError](const char* name) -> const char* {
    std::snprintf(blockError, sizeof blockError,
                  "bartcore state is missing required block '%s'", name);
    return blockError;
  };
  auto malformedBlock = [&blockError](const char* name) -> const char* {
    std::snprintf(blockError, sizeof blockError,
                  "bartcore state block '%s' is malformed", name);
    return blockError;
  };

  bartcore::SamplerStateData state;
  state.chains.resize(shape.numChains);

  // which columns could hold a missing value where the state was stored,
  // absent meaning not known: the state then installs as it is
  if (errorMessage == NULL &&
      !readMissingColumns(stateExpr, state.missingColumns))
    errorMessage = "malformed missing-value columns in bartcore state";

  SEXP cutPointsExpr = Rf_getAttrib(stateExpr, Rf_install("cutPoints"));
  if (errorMessage == NULL &&
      (Rf_isNull(cutPointsExpr) ||
       static_cast<size_t>(Rf_xlength(cutPointsExpr)) !=
         shape.numPredictors)) {
    errorMessage = "malformed cut points in bartcore state";
  } else if (errorMessage == NULL) {
    state.cutPoints.resize(shape.numPredictors);
    for (size_t j = 0; j < shape.numPredictors; ++j) {
      SEXP cutsExpr = VECTOR_ELT(cutPointsExpr, static_cast<R_xlen_t>(j));
      if (Rf_isNull(cutsExpr)) continue;
      if (!Rf_isReal(cutsExpr)) {
        errorMessage = "malformed cut points in bartcore state";
        break;
      }
      errorMessage = repeatedCutRefusal(REAL(cutsExpr), Rf_xlength(cutsExpr), j,
                                        "bartcore state");
      if (errorMessage != NULL) break;
      state.cutPoints[j].assign(
        REAL(cutsExpr), REAL(cutsExpr) + Rf_xlength(cutsExpr));
    }
  }

  SEXP cutMassExpr = Rf_getAttrib(stateExpr, Rf_install("cutMass"));
  if (errorMessage == NULL && !Rf_isNull(cutMassExpr))
    errorMessage = readStateCutMass(cutMassExpr, state);

  SEXP sampleNumExpr =
    PROTECT(Rf_getAttrib(stateExpr, Rf_install("currentSampleNum")));
  if (errorMessage == NULL) {
    if (!Rf_isInteger(sampleNumExpr) || Rf_xlength(sampleNumExpr) != 1 ||
        INTEGER(sampleNumExpr)[0] < 0)
      errorMessage = "malformed sample number in bartcore state";
    else
      state.currentSampleNum = static_cast<size_t>(INTEGER(sampleNumExpr)[0]);
  }
  UNPROTECT(1);

  SEXP recordedDrawsExpr =
    PROTECT(Rf_getAttrib(stateExpr, Rf_install("recordedDraws")));
  if (errorMessage == NULL) {
    if (!Rf_isInteger(recordedDrawsExpr) ||
        Rf_xlength(recordedDrawsExpr) != 1 ||
        INTEGER(recordedDrawsExpr)[0] < 0)
      errorMessage = "malformed recorded draw count in bartcore state";
    else
      state.recordedDraws =
        static_cast<size_t>(INTEGER(recordedDrawsExpr)[0]);
  }
  UNPROTECT(1);

  std::vector<size_t> layout = pooledMaskWords(sampler.data());
  for (size_t c = 0; c < shape.numChains && errorMessage == NULL; ++c) {
    SEXP chainExpr = VECTOR_ELT(stateExpr, static_cast<R_xlen_t>(c));
    bartcore::ChainStateData& chainState(state.chains[c]);

    SEXP forestsExpr = rc_getListElement(chainExpr, "forests");
    if (Rf_isNull(forestsExpr)) {
      errorMessage = missingBlock("forests");
      break;
    }
    if (TYPEOF(forestsExpr) != VECSXP) {
      errorMessage = malformedBlock("forests");
      break;
    }
    size_t numForests = static_cast<size_t>(Rf_xlength(forestsExpr));
    chainState.forests.resize(numForests);
    // every forest of a chain shares the leaf shape, so these dispatch flags
    // are chain-level
    size_t numLeafCovariates = shape.numLeafCovariates;
    for (size_t f = 0; f < numForests && errorMessage == NULL; ++f) {
      SEXP forestExpr = VECTOR_ELT(forestsExpr, static_cast<R_xlen_t>(f));
      bartcore::ForestStateData& fs(chainState.forests[f]);

      if (Rf_isNull(rc_getListElement(forestExpr, "tree.vars"))) {
        errorMessage = missingBlock("tree.vars");
        break;
      }
      if (!readFlatTrees(rc_getListElement(forestExpr, "tree.vars"),
                         rc_getListElement(forestExpr, "tree.values"),
                         rc_getListElement(forestExpr, "tree.sizes"),
                         rc_getListElement(forestExpr, "tree.flags"),
                         layout, fs.trees, &errorMessage))
        break;
      SEXP savedSizesExpr = rc_getListElement(forestExpr, "saved.sizes");
      if (!Rf_isNull(savedSizesExpr) &&
          !readFlatTrees(rc_getListElement(forestExpr, "saved.vars"),
                         rc_getListElement(forestExpr, "saved.values"),
                         savedSizesExpr,
                         rc_getListElement(forestExpr, "saved.flags"),
                         layout, fs.savedTrees, &errorMessage))
        break;

      // linear-leaf states must carry their slope arrays; function-valued
      // states carry fits slabs and variable-length saved blocks instead
      if (shape.usesFunctionLeaves) {
        if (Rf_isNull(rc_getListElement(forestExpr, "tree.params"))) {
          errorMessage = missingBlock("tree.params");
          break;
        }
        if (!readFunctionTreeParams(
              rc_getListElement(forestExpr, "tree.params"), fs.trees.size(),
              shape.numObservations, fs.treeParams, &errorMessage))
          break;
        if (!fs.savedTrees.empty() &&
            !readFunctionSavedParams(
              rc_getListElement(forestExpr, "saved.params"), fs.savedTrees,
              numLeafCovariates, fs.savedTreeParams, &errorMessage))
          break;
      } else if (numLeafCovariates > 0) {
        if (Rf_isNull(rc_getListElement(forestExpr, "tree.params"))) {
          errorMessage = missingBlock("tree.params");
          break;
        }
        if (!readTreeParams(rc_getListElement(forestExpr, "tree.params"),
                            fs.trees, numLeafCovariates, fs.treeParams,
                            &errorMessage))
          break;
        if (!fs.savedTrees.empty() &&
            !readTreeParams(rc_getListElement(forestExpr, "saved.params"),
                            fs.savedTrees, numLeafCovariates,
                            fs.savedTreeParams, &errorMessage))
          break;
      }

      // pooled-categorical states must carry their mask channels
      if (sampler.data().hasPooledCategorical) {
        if (Rf_isNull(rc_getListElement(forestExpr, "tree.masks"))) {
          errorMessage = missingBlock("tree.masks");
          break;
        }
        if (!readTreeMasks(
              rc_getListElement(forestExpr, "tree.masks"), fs.trees,
              layout, fs.treeMasks, &errorMessage))
          break;
        if (!fs.savedTrees.empty() &&
            !readTreeMasks(rc_getListElement(forestExpr, "saved.masks"),
                           fs.savedTrees, layout, fs.savedTreeMasks,
                           &errorMessage))
          break;
      }

      // OPTIONAL: present only where the saver drew k, and installed only
      // where this sampler does; absent leaves the sampler's own. A leaf.scale
      // block, which states written earlier carry, is model and not read.
      SEXP kExpr = rc_getListElement(forestExpr, "k");
      if (!Rf_isNull(kExpr)) {
        if (!Rf_isReal(kExpr) || Rf_xlength(kExpr) != 1) {
          errorMessage = malformedBlock("k");
          break;
        }
        fs.k = REAL(kExpr)[0];
      }

      // OPTIONAL, append-only: a linear or gp leaf's calibration, absent in a
      // state written before the blocks existed. Never installed, the
      // sampler keeping its own; lengths and values are judged against the
      // leaf by the engine's stateIsValid, and kept gp draws held to it
      // (Chain::lengthscaleStateFeasible).
      static const char* const calibrationNames[] = {
        "leaf.covariate.center", "leaf.covariate.scale", "leaf.lengthscales"
      };
      std::vector<double>* calibration[] = {
        &fs.leafCovariateCenters, &fs.leafCovariateScales, &fs.leafLengthscales
      };
      for (int j = 0; j < 3 && errorMessage == NULL; ++j) {
        SEXP valuesExpr = rc_getListElement(forestExpr, calibrationNames[j]);
        if (Rf_isNull(valuesExpr)) continue;
        if (!Rf_isReal(valuesExpr) || Rf_xlength(valuesExpr) == 0) {
          errorMessage = malformedBlock(calibrationNames[j]);
          break;
        }
        calibration[j]->assign(REAL(valuesExpr),
                               REAL(valuesExpr) + Rf_xlength(valuesExpr));
      }
      if (errorMessage != NULL) break;
    }
    if (errorMessage != NULL) break;

    // OPTIONAL as k is: present only where the saver drew sigma
    SEXP sigmaExpr = rc_getListElement(chainExpr, "sigma");
    if (!Rf_isNull(sigmaExpr)) {
      if (!Rf_isReal(sigmaExpr) || Rf_xlength(sigmaExpr) != 1) {
        errorMessage = malformedBlock("sigma");
        break;
      }
      chainState.sigma = REAL(sigmaExpr)[0];
    }

    // heteroscedastic variance forest: optional blocks, absent (empty) off a
    // variance state. stateIsValid refuses a variance sampler lacking them and
    // a homoscedastic sampler carrying them (the additive-block contract), and
    // pairs the saved buffer's size against the live capacity. readFlatTrees
    // and readTreeMasks carry no name channel, so their generic refusals are
    // re-stated here against the block that failed.
    SEXP varianceVarsExpr = rc_getListElement(chainExpr, "variance.vars");
    if (!Rf_isNull(varianceVarsExpr)) {
      if (!readFlatTrees(varianceVarsExpr,
                         rc_getListElement(chainExpr, "variance.values"),
                         rc_getListElement(chainExpr, "variance.sizes"),
                         rc_getListElement(chainExpr, "variance.flags"),
                         layout, chainState.varianceTrees,
                         &errorMessage)) {
        errorMessage = malformedBlock("variance.vars");
        break;
      }
      if (sampler.data().hasPooledCategorical &&
          !readTreeMasks(rc_getListElement(chainExpr, "variance.masks"),
                         chainState.varianceTrees, layout,
                         chainState.varianceTreeMasks, &errorMessage)) {
        errorMessage = malformedBlock("variance.masks");
        break;
      }
    }
    SEXP varianceSavedVarsExpr =
      rc_getListElement(chainExpr, "variance.saved.vars");
    if (!Rf_isNull(varianceSavedVarsExpr)) {
      if (!readFlatTrees(varianceSavedVarsExpr,
                         rc_getListElement(chainExpr, "variance.saved.values"),
                         rc_getListElement(chainExpr, "variance.saved.sizes"),
                         rc_getListElement(chainExpr, "variance.saved.flags"),
                         layout, chainState.savedVarianceTrees,
                         &errorMessage)) {
        errorMessage = malformedBlock("variance.saved.vars");
        break;
      }
      if (sampler.data().hasPooledCategorical &&
          !readTreeMasks(rc_getListElement(chainExpr, "variance.saved.masks"),
                         chainState.savedVarianceTrees, layout,
                         chainState.savedVarianceTreeMasks, &errorMessage)) {
        errorMessage = malformedBlock("variance.saved.masks");
        break;
      }
    }

    SEXP fitScaleExpr = rc_getListElement(chainExpr, "fit.scale");
    if (Rf_isNull(fitScaleExpr)) {
      errorMessage = missingBlock("fit.scale");
      break;
    }
    if (!Rf_isReal(fitScaleExpr) || Rf_xlength(fitScaleExpr) != 2) {
      errorMessage = malformedBlock("fit.scale");
      break;
    }
    chainState.fitMin = REAL(fitScaleExpr)[0];
    chainState.fitMax = REAL(fitScaleExpr)[1];

    SEXP latentsExpr = rc_getListElement(chainExpr, "latents");
    if (!Rf_isNull(latentsExpr)) {
      if (!Rf_isReal(latentsExpr)) {
        errorMessage = "malformed latents in bartcore state";
        break;
      }
      chainState.latents.assign(
        REAL(latentsExpr), REAL(latentsExpr) + Rf_xlength(latentsExpr));
    }

    // OPTIONAL: absent in a state whose chain had drawn no Polya-Gamma
    // latents or that was stored before the blocks existed, and every row is
    // then drawn fresh first
    SEXP latentsChangedExpr = rc_getListElement(chainExpr, "latents.changed");
    if (!Rf_isNull(latentsChangedExpr)) {
      if (!Rf_isLogical(latentsChangedExpr) ||
          Rf_xlength(latentsChangedExpr) != 1 ||
          LOGICAL(latentsChangedExpr)[0] == NA_LOGICAL) {
        errorMessage = malformedBlock("latents.changed");
        break;
      }
      chainState.latentHistory = LOGICAL(latentsChangedExpr)[0] != FALSE
        ? bartcore::LatentHistory::changed
        : bartcore::LatentHistory::unchanged;
    }
    SEXP markedRowsExpr = rc_getListElement(chainExpr, "marked.rows");
    if (!Rf_isNull(markedRowsExpr)) {
      if (!readMarkedRows(markedRowsExpr, shape.numObservations,
                          chainState.markedRows)) {
        errorMessage = malformedBlock("marked.rows");
        break;
      }
    }

    SEXP dartProbabilitiesExpr =
      rc_getListElement(chainExpr, "dart.probabilities");
    if (!Rf_isNull(dartProbabilitiesExpr)) {
      // the concentration is present only where the saver drew it
      SEXP dartAlphaExpr = rc_getListElement(chainExpr, "dart.alpha");
      SEXP dartSkippedExpr =
        rc_getListElement(chainExpr, "dart.updates.skipped");
      if (!Rf_isReal(dartProbabilitiesExpr) ||
          (!Rf_isNull(dartAlphaExpr) &&
           (!Rf_isReal(dartAlphaExpr) || Rf_xlength(dartAlphaExpr) != 1)) ||
          !Rf_isInteger(dartSkippedExpr) ||
          Rf_xlength(dartSkippedExpr) != 1 || INTEGER(dartSkippedExpr)[0] < 0) {
        errorMessage = "malformed dart state in bartcore state";
        break;
      }
      chainState.dartProbabilities.assign(
        REAL(dartProbabilitiesExpr),
        REAL(dartProbabilitiesExpr) + Rf_xlength(dartProbabilitiesExpr));
      if (!Rf_isNull(dartAlphaExpr)) chainState.dartAlpha = REAL(dartAlphaExpr)[0];
      chainState.dartNumUpdatesSkipped =
        static_cast<size_t>(INTEGER(dartSkippedExpr)[0]);
    }

    SEXP rngStateExpr = rc_getListElement(chainExpr, "rng.state");
    if (!Rf_isNull(rngStateExpr)) {
      if (!Rf_isInteger(rngStateExpr)) {
        errorMessage = "malformed rng state in bartcore state";
        break;
      }
      chainState.rngState.resize(
        static_cast<size_t>(Rf_xlength(rngStateExpr)) * sizeof(int));
      std::memcpy(chainState.rngState.data(), INTEGER(rngStateExpr),
                  chainState.rngState.size());
    }

    SEXP glueExpr = rc_getListElement(chainExpr, "glue");
    if (!Rf_isNull(glueExpr)) {
      if (!readAmplitudeGlue(glueExpr, chainState)) {
        errorMessage = "malformed amplitude glue in bartcore state";
        break;
      }
    }
    if (!reorderAmplitudes(levelOrderExpr, chainState)) {
      errorMessage = "the level order does not fit the state's amplitude glue";
      break;
    }

    // additive t-only block, present where the saver drew nu: absent leaves
    // the NaN default and the sampler's own df
    SEXP residDfExpr = rc_getListElement(chainExpr, "resid.df");
    if (!Rf_isNull(residDfExpr)) {
      if (!Rf_isReal(residDfExpr) || Rf_xlength(residDfExpr) != 1) {
        errorMessage = malformedBlock("resid.df");
        break;
      }
      chainState.residualDf = REAL(residDfExpr)[0];
    }

    // additive ordinal-only block: absent (an old or non-ordinal state) leaves
    // the vector empty, which stateIsValid refuses only for an ordinal sampler
    SEXP ordinalThresholdsExpr = rc_getListElement(chainExpr, "thresholds");
    if (!Rf_isNull(ordinalThresholdsExpr)) {
      if (!Rf_isReal(ordinalThresholdsExpr)) {
        errorMessage = malformedBlock("thresholds");
        break;
      }
      chainState.ordinalThresholds.assign(
        REAL(ordinalThresholdsExpr),
        REAL(ordinalThresholdsExpr) + Rf_xlength(ordinalThresholdsExpr));
    }

    // additive nbinom-only block, present where the saver drew r: absent
    // leaves the NaN default and the sampler's own shape
    SEXP shapeExpr = rc_getListElement(chainExpr, "shape");
    if (!Rf_isNull(shapeExpr)) {
      if (!Rf_isReal(shapeExpr) || Rf_xlength(shapeExpr) != 1) {
        errorMessage = malformedBlock("shape");
        break;
      }
      chainState.shape = REAL(shapeExpr)[0];
    }
  }

  // A store switched on or resized through the flat API is recorded in no R
  // object's control, so a sampler re-created from that control (after a save
  // and load) holds another capacity than the state it continues. On that
  // path, and only there, a state whose saved trees declare a capacity is
  // judged against it and the store takes it once the state is accepted; a
  // refused state leaves the store and its draws alone.
  size_t adoptCapacity = bartcore::keepStoreCapacity;
  if (adoptStoreCapacity && errorMessage == NULL &&
      !state.chains[0].forests.empty()) {
    const bartcore::ForestStateData& forestState = state.chains[0].forests[0];
    size_t numTrees = forestState.trees.size();
    if (!forestState.savedTrees.empty() && numTrees > 0 &&
        forestState.savedTrees.size() % numTrees == 0)
      adoptCapacity = forestState.savedTrees.size() / numTrees;
  }

  bool lengthscaleRefused = false, notClean = false;
  bool restored = false;
  if (errorMessage == NULL) {
    bartcore_bridge::CapturedError restoreError;
    captureExceptions(restoreError, [&]() {
      restored = sampler.setState(state, currentPredictors,
                                  &lengthscaleRefused, nullptr, adoptCapacity,
                                  force, &notClean, gridDiffers);
    });
    if (restoreError.failed)
      errorMessage = "state's saved trees cannot be stored by this sampler";
  }
  {
    bartcore::SamplerStateData empty;
    std::swap(state, empty);  // free before a potential longjmp
    std::vector<size_t>().swap(layout);
  }
  if (errorMessage != NULL) Rf_error("%s", errorMessage);
  if (lengthscaleRefused)
    Rf_error("state holds saved gp draws made under another covariate "
             "standardization or other lengthscales than this sampler holds; "
             "a saved draw replays only under the standardization and kernel "
             "it was drawn with");
  // declined, not refused: the state fits and a tree of it would have to be
  // changed, which only a forced call does. Nothing was touched. An installed
  // state draws nothing: the next sweep draws the latents under the weights
  // and censoring in force here, whatever the state was stored under.
  if (notClean) return false;
  if (!restored)
    Rf_error("state is not consistent with this sampler");

  return true;
}

// How a warm-start donor's columns land on this sampler's, as the caller
// matched them by name; 0-based, -1 where nothing matches. columns: per donor
// column, this sampler's. levels: per donor column, empty or, for an
// unordered factor, per donor code this sampler's code; an empty entry reads
// the codes as they stand. cuts: per donor column, empty or, for a column
// this sampler holds as an ordered factor, per donor cut point this sampler's.
// unseen: per column of this sampler, the levels the donor lacks, ascending.
// covariates: empty or, between linear leaves, per leaf covariate of this
// sampler the donor's.
struct DonorMaps {
  std::vector<int> columns;
  std::vector<std::vector<int>> levels, cuts;
  std::vector<std::vector<std::uint32_t>> unseen;
  std::vector<int> covariates;
};

// Reads one map of DonorMaps from \p mapExpr, an integer vector of 1-based
// targets or NA, into \p map. Every target is at most \p bound; with
// \p ascending, they are none NA and ascending. Returns false where the
// vector is not one.
static bool readTargetMap(SEXP mapExpr, int bound, bool ascending,
                          std::vector<int>& map) {
  if (!Rf_isInteger(mapExpr)) return false;
  R_xlen_t length = Rf_xlength(mapExpr);
  const int* targets = INTEGER(mapExpr);
  map.resize(static_cast<size_t>(length));
  for (R_xlen_t k = 0; k < length; ++k) {
    int target = targets[k];
    if (target == NA_INTEGER && !ascending) {
      map[static_cast<size_t>(k)] = -1;
      continue;
    }
    if (target == NA_INTEGER || target < 1 || target > bound ||
        (ascending && k > 0 && target <= targets[k - 1]))
      return false;
    map[static_cast<size_t>(k)] = target - 1;
  }
  return true;
}

// Reads the list R's warmStartMaps builds into \p maps, against this
// sampler's store and its \p numLeafCovariates. A level map stands on an
// unordered factor of this sampler or on a donor column it lacks, which
// needs one to give the column's level count, and a cut map on an ordered
// factor of this sampler. Returns false where the list is not one.
static bool readDonorMaps(SEXP mapsExpr, const bartcore::ColumnStore& store,
                          size_t numLeafCovariates, DonorMaps& maps) {
  if (TYPEOF(mapsExpr) != VECSXP) return false;
  SEXP columnsExpr = rc_getListElement(mapsExpr, "columns");
  SEXP levelsExpr = rc_getListElement(mapsExpr, "levels");
  SEXP cutsExpr = rc_getListElement(mapsExpr, "cuts");
  SEXP unseenExpr = rc_getListElement(mapsExpr, "unseen");
  SEXP covariatesExpr = rc_getListElement(mapsExpr, "covariates");
  int numPredictors = static_cast<int>(store.numPredictors);
  if (!readTargetMap(columnsExpr, numPredictors, false, maps.columns) ||
      maps.columns.empty())
    return false;
  size_t numDonorColumns = maps.columns.size();
  if (TYPEOF(levelsExpr) != VECSXP || TYPEOF(cutsExpr) != VECSXP ||
      TYPEOF(unseenExpr) != VECSXP ||
      static_cast<size_t>(Rf_xlength(levelsExpr)) != numDonorColumns ||
      static_cast<size_t>(Rf_xlength(cutsExpr)) != numDonorColumns ||
      static_cast<size_t>(Rf_xlength(unseenExpr)) != store.numPredictors)
    return false;
  std::vector<std::uint8_t> taken(store.numPredictors, 0);
  maps.levels.resize(numDonorColumns);
  maps.cuts.resize(numDonorColumns);
  for (size_t i = 0; i < numDonorColumns; ++i) {
    int j = maps.columns[i];
    if (j >= 0 && taken[static_cast<size_t>(j)]++ != 0) return false;
    SEXP levelExpr = VECTOR_ELT(levelsExpr, static_cast<R_xlen_t>(i));
    SEXP cutExpr = VECTOR_ELT(cutsExpr, static_cast<R_xlen_t>(i));
    if (!Rf_isNull(levelExpr)) {
      if (j >= 0 && !store.splitsBySubset(static_cast<size_t>(j))) return false;
      int bound = j >= 0
        ? static_cast<int>(store.categoryCounts[static_cast<size_t>(j)]) : 0;
      if (!readTargetMap(levelExpr, bound, false, maps.levels[i]) ||
          maps.levels[i].empty())
        return false;
    }
    if (!Rf_isNull(cutExpr)) {
      if (j < 0 || store.types[static_cast<size_t>(j)] !=
                     bartcore::ColumnKind::orderedFactor)
        return false;
      int bound =
        static_cast<int>(store.cutPoints[static_cast<size_t>(j)].size());
      if (!readTargetMap(cutExpr, bound, false, maps.cuts[i])) return false;
    }
  }
  maps.unseen.resize(store.numPredictors);
  for (size_t j = 0; j < store.numPredictors; ++j) {
    SEXP codesExpr = VECTOR_ELT(unseenExpr, static_cast<R_xlen_t>(j));
    if (Rf_isNull(codesExpr)) continue;
    std::vector<int> codes;
    if (!store.splitsBySubset(j) ||
        !readTargetMap(codesExpr, static_cast<int>(store.categoryCounts[j]),
                       true, codes))
      return false;
    maps.unseen[j].assign(codes.begin(), codes.end());
  }
  return Rf_isNull(covariatesExpr) ||
         (readTargetMap(covariatesExpr, std::numeric_limits<int>::max(), false,
                        maps.covariates) &&
          maps.covariates.size() == numLeafCovariates);
}

// Moves flattened donor trees and their pooled mask channels \p masks, read
// in the donor's \p donorLayout, onto this sampler's columns by \p maps:
// each split's column, an unordered split's levels, written inline or pooled
// as this store holds the column, and an ordered split's point, from
// \p donorCuts to this store's. A split the store cannot hold, on a column it
// lacks or at a donor point with no place among its own, becomes
// unplacedVariable, taking no mask words. Returns an error string, or NULL.
static const char* relabelFlatTrees(
    std::vector<std::vector<bartcore::FlatNode>>& trees,
    std::vector<std::vector<std::uint64_t>>& masks,
    const DonorMaps& maps, const std::vector<size_t>& donorLayout,
    const std::vector<std::vector<double>>& donorCuts,
    const bartcore::ColumnStore& store) {
  std::vector<std::vector<std::uint64_t>> moved(trees.size());
  for (size_t t = 0; t < trees.size(); ++t) {
    const std::vector<std::uint64_t>* donorWords =
      t < masks.size() ? &masks[t] : nullptr;
    for (bartcore::FlatNode& node : trees[t]) {
      if (node.variable == bartcore::invalidVariable) continue;
      size_t i = static_cast<size_t>(node.variable);
      if (i >= maps.columns.size()) return "malformed trees in warm-start donor";
      int target = maps.columns[i];
      size_t numDonorWords = donorLayout[i];
      node.numMaskWords = 0;
      if (target < 0) {
        node.variable = bartcore::unplacedVariable;
        continue;
      }
      size_t j = static_cast<size_t>(target);
      node.variable = target;
      if (!store.splitsBySubset(j)) {
        const std::vector<int>& cutMap = maps.cuts[i];
        if (cutMap.empty()) continue;
        const std::vector<double>& from = donorCuts[i];
        size_t d = static_cast<size_t>(
          std::lower_bound(from.begin(), from.end(), node.value) -
          from.begin());
        if (d == from.size() || from[d] != node.value || cutMap[d] < 0)
          node.variable = bartcore::unplacedVariable;
        else
          node.value = store.cutPoints[j][static_cast<size_t>(cutMap[d])];
        continue;
      }
      std::uint32_t numLevels = store.categoryCounts[j];
      std::vector<std::uint64_t> words(bartcore::maskWordsForCount(numLevels),
                                       0);
      const std::uint64_t* given = &node.mask;
      if (numDonorWords > 0) {
        if (donorWords == nullptr ||
            node.maskOffset + numDonorWords > donorWords->size())
          return "malformed trees in warm-start donor";
        given = donorWords->data() + node.maskOffset;
      }
      const std::vector<int>& levelMap = maps.levels[i];
      if (levelMap.empty()) {
        // read as stored: the donor's layout is this store's
        std::copy(given, given + words.size(), words.begin());
      } else {
        for (size_t c = 0; c < levelMap.size(); ++c)
          if (levelMap[c] >= 0 &&
              bartcore::maskTestBit(given, static_cast<std::uint32_t>(c)))
            bartcore::maskSetBit(words.data(),
                                 static_cast<std::uint32_t>(levelMap[c]));
      }
      if (store.columnIsPooled(j)) {
        node.maskOffset = moved[t].size();
        node.numMaskWords = static_cast<std::uint32_t>(words.size());
        moved[t].insert(moved[t].end(), words.begin(), words.end());
        bartcore::setFlatKind(node, bartcore::FlatKind::categoricalPooled);
      } else {
        node.mask = words[0];
        bartcore::setFlatKind(node, bartcore::FlatKind::categoricalInline);
      }
    }
  }
  if (store.hasPooledCategorical)
    masks.swap(moved);
  else
    masks.clear();
  return NULL;
}

// Moves a linear donor's slopes, \p numDonorSlopes a leaf, onto this
// sampler's covariates by \p covariates, one block a leaf; a covariate the
// donor lacks holds 0. Returns false where the blocks are not whole.
static bool relabelSlopes(std::vector<std::vector<double>>& params,
                          size_t numDonorSlopes,
                          const std::vector<int>& covariates) {
  for (int k : covariates)
    if (k >= static_cast<int>(numDonorSlopes)) return false;
  for (std::vector<double>& block : params) {
    if (numDonorSlopes == 0 || block.size() % numDonorSlopes != 0) return false;
    size_t numLeaves = block.size() / numDonorSlopes;
    std::vector<double> moved(numLeaves * covariates.size(), 0.0);
    for (size_t leaf = 0; leaf < numLeaves; ++leaf)
      for (size_t k = 0; k < covariates.size(); ++k)
        if (covariates[k] >= 0)
          moved[leaf * covariates.size() + k] =
            block[leaf * numDonorSlopes + static_cast<size_t>(covariates[k])];
    block.swap(moved);
  }
  return true;
}

// Parses a "bartcoreState" donor into a SamplerStateData for a warm start,
// validating flat trees against the destination sampler's data. Only the
// channels a warm start consumes are read (trees, leaf params, masks, k,
// sigma, the fit scale, DART, the amplitude glue and the record of missable
// columns); latents, rng and a leaf's standardization are left alone, the
// destination redrawing the first two and keeping its own of the last.
// Function-leaf donors seed from their live trees, so their saved channel is
// skipped. The donor's own chain count is honored (a short donor may seed
// many chains). Each forest's leaf blocks are read in the donor's own shape,
// which leaves receives: no tree.params is constant leaves, lengthscales
// beside it gp fits, its length a tree's rows times the tree count, and
// otherwise slopes, its length the covariates times the leaf count; every
// forest gives the same. The engine holds the trees' blocks to that shape
// and judges it against this sampler's leaves. Returns an error string, or
// NULL, rather than longjmping so the caller can free state first; a string
// naming counts or a column is written to a static buffer.
//
// With \p maps, the donor's columns are matched to this sampler's by them
// rather than by position: the donor's trees are read in its own layout and
// moved onto this sampler's columns (relabelFlatTrees), linear slopes onto
// its covariates, and the record of missable columns, the donor's grids and
// its DART weights, which go only where the two hold one set of columns,
// with them. \p relabeling receives what the engine is to draw and say for
// it.
static const char* readWarmStartState(SEXP stateExpr,
                                      bartcore::SamplerBase& sampler,
                                      const DonorMaps* maps,
                                      bartcore::SamplerStateData& state,
                                      bartcore::DonorLeafShape& leaves,
                                      bartcore::DonorRelabeling& relabeling) {
  static char message[200];
  bartcore::SamplerShape shape = sampler.shape();
  const bartcore::ColumnStore& store = sampler.data();
  size_t numChains = static_cast<size_t>(Rf_xlength(stateExpr));
  if (numChains == 0) return "warm-start donor holds no chains";

  size_t numDonorColumns =
    maps != nullptr ? maps->columns.size() : shape.numPredictors;
  SEXP cutPointsExpr = Rf_getAttrib(stateExpr, Rf_install("cutPoints"));
  if (Rf_isNull(cutPointsExpr) || TYPEOF(cutPointsExpr) != VECSXP)
    return "malformed cut points in warm-start donor";
  if (static_cast<size_t>(Rf_xlength(cutPointsExpr)) != numDonorColumns) {
    std::snprintf(message, sizeof message,
                  "warm-start donor was fit to %d predictors and this sampler "
                  "holds %d", static_cast<int>(Rf_xlength(cutPointsExpr)),
                  static_cast<int>(numDonorColumns));
    return message;
  }
  // the donor's grids by its own columns, and the side-channel words a split
  // on each takes in its trees: this store's for a column read as it stands,
  // the donor's level count's for one whose levels are mapped
  std::vector<std::vector<double>> donorCuts(numDonorColumns);
  std::vector<size_t> layout = pooledMaskWords(store);
  if (maps != nullptr) layout.assign(numDonorColumns, 0);
  for (size_t i = 0; i < numDonorColumns; ++i) {
    SEXP cutsExpr = VECTOR_ELT(cutPointsExpr, static_cast<R_xlen_t>(i));
    int target = maps != nullptr ? maps->columns[i] : static_cast<int>(i);
    if (maps != nullptr && Rf_isNull(cutsExpr)) {
      const std::vector<int>& levelMap = maps->levels[i];
      if (target < 0 && levelMap.empty())
        return "malformed warm-start maps";
      std::uint32_t numLevels = !levelMap.empty()
        ? static_cast<std::uint32_t>(levelMap.size())
        : store.categoryCounts[static_cast<size_t>(target)];
      size_t numWords = bartcore::maskWordsForCount(numLevels);
      layout[i] = numWords > 1 ? numWords : 0;
    }
    if (target < 0) {
      if (!Rf_isNull(cutsExpr) && !Rf_isReal(cutsExpr))
        return "malformed cut points in warm-start donor";
    } else {
      size_t j = static_cast<size_t>(target);
      // a subset split on one side only is another column, and so is an
      // ordered factor here on other points unless its cuts are mapped. A
      // numeric column records at least one cut point, one over a column of
      // one value, so a donor's column without them is an unordered factor
      if (store.splitsBySubset(j) ? !Rf_isNull(cutsExpr)
                                  : Rf_isNull(cutsExpr) &&
                                      !store.cutPoints[j].empty()) {
        std::snprintf(message, sizeof message,
                      "warm-start donor's column %d is %s and this sampler's "
                      "%s", static_cast<int>(i + 1),
                      Rf_isNull(cutsExpr) ? "an unordered factor" : "numeric",
                      Rf_isNull(cutsExpr) ? "numeric" : "an unordered factor");
        return message;
      }
      if (Rf_isNull(cutsExpr)) continue;
      if (!Rf_isReal(cutsExpr))
        return "malformed cut points in warm-start donor";
      const std::vector<double>& own = store.cutPoints[j];
      if (store.types[j] == bartcore::ColumnKind::orderedFactor &&
          (maps == nullptr || maps->cuts[i].empty()) &&
          (static_cast<size_t>(Rf_xlength(cutsExpr)) != own.size() ||
           !std::equal(own.begin(), own.end(), REAL(cutsExpr)))) {
        std::snprintf(message, sizeof message,
                      "warm-start donor's column %d is not on the cut points "
                      "of this sampler's ordered factor",
                      static_cast<int>(i + 1));
        return message;
      }
    }
    if (Rf_isNull(cutsExpr)) continue;
    const char* repeated = repeatedCutRefusal(
      REAL(cutsExpr), Rf_xlength(cutsExpr), i, "warm-start donor");
    if (repeated != NULL) return repeated;
    donorCuts[i].assign(REAL(cutsExpr), REAL(cutsExpr) + Rf_xlength(cutsExpr));
    if (maps != nullptr && !maps->cuts[i].empty() &&
        maps->cuts[i].size() != donorCuts[i].size())
      return "malformed warm-start maps";
  }
  // the grids the trees are on, by this sampler's columns: a mapped ordered
  // split moves to this sampler's points, and a column the donor lacks holds
  // none of its splits
  if (maps == nullptr) {
    state.cutPoints.swap(donorCuts);
  } else {
    state.cutPoints = store.cutPoints;
    for (size_t i = 0; i < numDonorColumns; ++i)
      if (maps->columns[i] >= 0 && maps->cuts[i].empty())
        state.cutPoints[static_cast<size_t>(maps->columns[i])] = donorCuts[i];
  }

  // the donor pool is addressed by DRAW, so the donor's own write position and
  // draw count are read here rather than left to setState
  SEXP sampleNumExpr = Rf_getAttrib(stateExpr, Rf_install("currentSampleNum"));
  SEXP recordedDrawsExpr = Rf_getAttrib(stateExpr, Rf_install("recordedDraws"));
  if (!Rf_isInteger(sampleNumExpr) || Rf_xlength(sampleNumExpr) != 1 ||
      INTEGER(sampleNumExpr)[0] < 0 || !Rf_isInteger(recordedDrawsExpr) ||
      Rf_xlength(recordedDrawsExpr) != 1 || INTEGER(recordedDrawsExpr)[0] < 0)
    return "malformed sample position in warm-start donor";
  state.currentSampleNum = static_cast<size_t>(INTEGER(sampleNumExpr)[0]);
  state.recordedDraws = static_cast<size_t>(INTEGER(recordedDrawsExpr)[0]);

  // which columns the donor's data could hold a missing value in: a rule on
  // any other this sampler can draws its direction at the install. Absent,
  // nothing is drawn
  if (!readMissingColumns(stateExpr, state.missingColumns))
    return "malformed missing-value columns in warm-start donor";

  bool donorHasPooled =
    std::any_of(layout.begin(), layout.end(), [](size_t w) { return w > 0; });
  const char* errorMessage = NULL;
  state.chains.resize(numChains);
  bool shapeRead = false;
  for (size_t c = 0; c < numChains && errorMessage == NULL; ++c) {
    SEXP chainExpr = VECTOR_ELT(stateExpr, static_cast<R_xlen_t>(c));
    bartcore::ChainStateData& chainState(state.chains[c]);

    SEXP forestsExpr = rc_getListElement(chainExpr, "forests");
    if (Rf_isNull(forestsExpr) || TYPEOF(forestsExpr) != VECSXP) {
      errorMessage = "malformed forests in warm-start donor";
      break;
    }
    size_t numForests = static_cast<size_t>(Rf_xlength(forestsExpr));
    if (numForests == 0) {
      // the donor pool reads each chain's first forest, and a chain that
      // declares none never reaches the engine's own shape check
      errorMessage = "warm-start donor chain holds no forests";
      break;
    }
    chainState.forests.resize(numForests);
    for (size_t f = 0; f < numForests && errorMessage == NULL; ++f) {
      SEXP forestExpr = VECTOR_ELT(forestsExpr, static_cast<R_xlen_t>(f));
      bartcore::ForestStateData& fs(chainState.forests[f]);

      if (!readFlatTrees(rc_getListElement(forestExpr, "tree.vars"),
                         rc_getListElement(forestExpr, "tree.values"),
                         rc_getListElement(forestExpr, "tree.sizes"),
                         rc_getListElement(forestExpr, "tree.flags"),
                         layout, fs.trees, &errorMessage))
        break;
      // the leaves this forest's blocks give
      using Kind = bartcore::DonorLeafShape::Kind;
      SEXP paramsExpr = rc_getListElement(forestExpr, "tree.params");
      size_t numParams = Rf_isReal(paramsExpr)
        ? static_cast<size_t>(Rf_xlength(paramsExpr)) : 0;
      size_t numLeaves = 0;
      for (const std::vector<bartcore::FlatNode>& tree : fs.trees)
        numLeaves += (tree.size() + 1) / 2;
      bartcore::DonorLeafShape read;
      if (Rf_isNull(paramsExpr)) {
        read.kind = Kind::constant;
      } else if (!Rf_isNull(rc_getListElement(forestExpr, "leaf.lengthscales"))) {
        read.kind = Kind::gp;
        read.numObservations = fs.trees.empty() ? 0 : numParams / fs.trees.size();
      } else {
        read.kind = Kind::linear;
        read.numCovariates = numLeaves == 0 ? 0 : numParams / numLeaves;
      }
      if ((read.kind != Kind::constant &&
           read.numObservations + read.numCovariates == 0) ||
          (shapeRead && (read.kind != leaves.kind ||
                         read.numCovariates != leaves.numCovariates ||
                         read.numObservations != leaves.numObservations))) {
        errorMessage = "malformed leaf parameters in warm-start donor";
        break;
      }
      leaves = read;
      shapeRead = true;

      SEXP savedSizesExpr = rc_getListElement(forestExpr, "saved.sizes");
      if (read.kind != Kind::gp && !Rf_isNull(savedSizesExpr) &&
          !readFlatTrees(rc_getListElement(forestExpr, "saved.vars"),
                         rc_getListElement(forestExpr, "saved.values"),
                         savedSizesExpr, rc_getListElement(forestExpr,
                         "saved.flags"), layout, fs.savedTrees,
                         &errorMessage))
        break;

      if (read.kind == Kind::gp) {
        if (!readFunctionTreeParams(paramsExpr, fs.trees.size(),
                                    read.numObservations, fs.treeParams,
                                    &errorMessage))
          break;
      } else if (read.kind == Kind::linear) {
        if (!readTreeParams(paramsExpr, fs.trees, read.numCovariates,
                            fs.treeParams, &errorMessage))
          break;
        if (!fs.savedTrees.empty() &&
            !readTreeParams(rc_getListElement(forestExpr, "saved.params"),
                            fs.savedTrees, read.numCovariates,
                            fs.savedTreeParams, &errorMessage))
          break;
      }

      if (donorHasPooled) {
        if (!readTreeMasks(
              rc_getListElement(forestExpr, "tree.masks"), fs.trees,
              layout, fs.treeMasks, &errorMessage))
          break;
        if (!fs.savedTrees.empty() &&
            !readTreeMasks(rc_getListElement(forestExpr, "saved.masks"),
                           fs.savedTrees, layout, fs.savedTreeMasks,
                           &errorMessage))
          break;
      }

      // optional as in the setState parser above; the leaf scale is not read:
      // a warm start keeps this sampler's model
      SEXP kExpr = rc_getListElement(forestExpr, "k");
      if (!Rf_isNull(kExpr)) {
        if (!Rf_isReal(kExpr) || Rf_xlength(kExpr) != 1) {
          errorMessage = "malformed parameters in warm-start donor";
          break;
        }
        fs.k = REAL(kExpr)[0];
      }
    }
    if (errorMessage != NULL) break;

    SEXP sigmaExpr = rc_getListElement(chainExpr, "sigma");
    SEXP fitScaleExpr = rc_getListElement(chainExpr, "fit.scale");
    if ((!Rf_isNull(sigmaExpr) &&
         (!Rf_isReal(sigmaExpr) || Rf_xlength(sigmaExpr) != 1)) ||
        !Rf_isReal(fitScaleExpr) || Rf_xlength(fitScaleExpr) != 2) {
      errorMessage = "malformed parameters in warm-start donor";
      break;
    }
    if (!Rf_isNull(sigmaExpr)) chainState.sigma = REAL(sigmaExpr)[0];
    chainState.fitMin = REAL(fitScaleExpr)[0];
    chainState.fitMax = REAL(fitScaleExpr)[1];

    SEXP dartProbabilitiesExpr =
      rc_getListElement(chainExpr, "dart.probabilities");
    if (!Rf_isNull(dartProbabilitiesExpr)) {
      SEXP dartAlphaExpr = rc_getListElement(chainExpr, "dart.alpha");
      SEXP dartSkippedExpr =
        rc_getListElement(chainExpr, "dart.updates.skipped");
      if (!Rf_isReal(dartProbabilitiesExpr) ||
          (!Rf_isNull(dartAlphaExpr) &&
           (!Rf_isReal(dartAlphaExpr) || Rf_xlength(dartAlphaExpr) != 1)) ||
          !Rf_isInteger(dartSkippedExpr) ||
          Rf_xlength(dartSkippedExpr) != 1 || INTEGER(dartSkippedExpr)[0] < 0) {
        errorMessage = "malformed dart state in warm-start donor";
        break;
      }
      chainState.dartProbabilities.assign(
        REAL(dartProbabilitiesExpr),
        REAL(dartProbabilitiesExpr) + Rf_xlength(dartProbabilitiesExpr));
      if (!Rf_isNull(dartAlphaExpr)) chainState.dartAlpha = REAL(dartAlphaExpr)[0];
      chainState.dartNumUpdatesSkipped =
        static_cast<size_t>(INTEGER(dartSkippedExpr)[0]);
    }

    SEXP glueExpr = rc_getListElement(chainExpr, "glue");
    if (!Rf_isNull(glueExpr)) {
      if (!readAmplitudeGlue(glueExpr, chainState)) {
        errorMessage = "malformed amplitude glue in warm-start donor";
        break;
      }
    }

    // the LIVE and SAVED variance trees with their mask channels, as in the
    // setState parser: installForests installs the live pair for a
    // live-sourced start and slices the saved buffer for a slot-sourced one.
    // Both blocks stay OPTIONAL here - a donor lacking the saved one is
    // adjudicated by installForests, which knows the slot the caller asked
    // for; the parser cannot.
    SEXP varianceVarsExpr = rc_getListElement(chainExpr, "variance.vars");
    if (!Rf_isNull(varianceVarsExpr)) {
      if (!readFlatTrees(varianceVarsExpr,
                         rc_getListElement(chainExpr, "variance.values"),
                         rc_getListElement(chainExpr, "variance.sizes"),
                         rc_getListElement(chainExpr, "variance.flags"),
                         layout, chainState.varianceTrees,
                         &errorMessage))
        break;
      if (donorHasPooled &&
          !readTreeMasks(rc_getListElement(chainExpr, "variance.masks"),
                         chainState.varianceTrees, layout,
                         chainState.varianceTreeMasks, &errorMessage))
        break;
    }
    SEXP varianceSavedVarsExpr =
      rc_getListElement(chainExpr, "variance.saved.vars");
    if (!Rf_isNull(varianceSavedVarsExpr)) {
      if (!readFlatTrees(varianceSavedVarsExpr,
                         rc_getListElement(chainExpr, "variance.saved.values"),
                         rc_getListElement(chainExpr, "variance.saved.sizes"),
                         rc_getListElement(chainExpr, "variance.saved.flags"),
                         layout, chainState.savedVarianceTrees,
                         &errorMessage))
        break;
      if (donorHasPooled &&
          !readTreeMasks(rc_getListElement(chainExpr, "variance.saved.masks"),
                         chainState.savedVarianceTrees, layout,
                         chainState.savedVarianceTreeMasks, &errorMessage))
        break;
    }
  }
  if (errorMessage != NULL || maps == nullptr) return errorMessage;

  // the remap: every draw, live and kept, of every forest
  using Kind = bartcore::DonorLeafShape::Kind;
  bool slopesMapped = leaves.kind == Kind::linear && !maps->covariates.empty();
  if (!maps->covariates.empty() && !slopesMapped)
    return "malformed warm-start maps";
  bool bijection = numDonorColumns == shape.numPredictors &&
    std::find(maps->columns.begin(), maps->columns.end(), -1) ==
      maps->columns.end();
  auto relabel = [&](std::vector<std::vector<bartcore::FlatNode>>& trees,
                     std::vector<std::vector<std::uint64_t>>& masks) {
    errorMessage =
      relabelFlatTrees(trees, masks, *maps, layout, donorCuts, store);
    return errorMessage == NULL;
  };
  for (bartcore::ChainStateData& chainState : state.chains) {
    for (bartcore::ForestStateData& fs : chainState.forests) {
      if (!relabel(fs.trees, fs.treeMasks) ||
          !relabel(fs.savedTrees, fs.savedTreeMasks))
        return errorMessage;
      if (slopesMapped &&
          (!relabelSlopes(fs.treeParams, leaves.numCovariates,
                          maps->covariates) ||
           !relabelSlopes(fs.savedTreeParams, leaves.numCovariates,
                          maps->covariates)))
        return "malformed leaf parameters in warm-start donor";
    }
    if (!relabel(chainState.varianceTrees, chainState.varianceTreeMasks) ||
        !relabel(chainState.savedVarianceTrees,
                 chainState.savedVarianceTreeMasks))
      return errorMessage;
    // weights on another set of columns say nothing of these
    std::vector<double>& weights = chainState.dartProbabilities;
    if (!weights.empty() && (!bijection || weights.size() != numDonorColumns)) {
      weights.clear();
    } else if (!weights.empty()) {
      std::vector<double> moved(shape.numPredictors);
      for (size_t i = 0; i < numDonorColumns; ++i)
        moved[static_cast<size_t>(maps->columns[i])] = weights[i];
      weights.swap(moved);
    }
  }
  if (slopesMapped) {
    std::vector<std::uint8_t> kept(leaves.numCovariates, 0);
    for (int k : maps->covariates) {
      if (k >= 0)
        kept[static_cast<size_t>(k)] = 1;
      else
        relabeling.slopesStartedAtZero = true;
    }
    relabeling.slopesLeftBehind =
      std::find(kept.begin(), kept.end(), 0) != kept.end();
    leaves.numCovariates = maps->covariates.size();
  }
  // a column the donor lacks held none of its splits, so draws none
  if (!state.missingColumns.empty()) {
    if (state.missingColumns.size() != numDonorColumns)
      return "malformed missing-value columns in warm-start donor";
    std::vector<std::uint8_t> moved(shape.numPredictors, 1);
    for (size_t i = 0; i < numDonorColumns; ++i)
      if (maps->columns[i] >= 0)
        moved[static_cast<size_t>(maps->columns[i])] = state.missingColumns[i];
    state.missingColumns.swap(moved);
  }
  relabeling.unseenCategories = maps->unseen;
  return NULL;
}

bool installForests(bartcore::SamplerBase& sampler, SEXP donorStateExpr,
                    SEXP samplesExpr, SEXP mapsExpr,
                    const double* currentPredictors, bool force,
                    SEXP reportExpr) {
  if (!Rf_inherits(donorStateExpr, "bartcoreState"))
    Rf_error("'warm.start' must supply a bartcore state object");

  SEXP formatVersionExpr =
    PROTECT(Rf_getAttrib(donorStateExpr, Rf_install("formatVersion")));
  int formatVersion = Rf_isInteger(formatVersionExpr) &&
      Rf_xlength(formatVersionExpr) == 1 ? INTEGER(formatVersionExpr)[0] : 0;
  UNPROTECT(1);
  if (formatVersion < minReadableStateFormatVersion)
    Rf_error("warm-start donor encoding version %d predates the oldest this "
             "dbarts (%d) can read; re-fit the donor",
             formatVersion, minReadableStateFormatVersion);

  bartcore::SamplerStateData donor;
  bartcore::DonorLeafShape leaves;
  DonorMaps maps;
  bartcore::DonorRelabeling relabeling;
  bool mapped = !Rf_isNull(mapsExpr);
  const char* errorMessage = NULL;
  if (mapped && !readDonorMaps(mapsExpr, sampler.data(),
                               sampler.shape().numLeafCovariates, maps))
    errorMessage = "malformed warm-start maps";
  if (errorMessage == NULL)
    errorMessage = readWarmStartState(donorStateExpr, sampler,
                                      mapped ? &maps : nullptr, donor, leaves,
                                      relabeling);

  // The mapping vectors live in a scope that closes before any Rf_error, so
  // the longjmp cannot leak them.
  bartcore::WarmStartResult result = bartcore::WarmStartResult::ok;
  {
    // Donor pool of (chain, slot): the donor's RECORDED draws, oldest first -
    // the order predict and getTrees report, so 'samples' names the same draw
    // they do - or each donor chain's live forest (slot -1) when it kept no
    // trees, or kept a store nothing was recorded into.
    std::vector<std::pair<size_t, int>> pool;
    if (errorMessage == NULL) {
      for (size_t dc = 0; dc < donor.chains.size(); ++dc) {
        const bartcore::ForestStateData& f0 = donor.chains[dc].forests[0];
        size_t capacity = !f0.savedTrees.empty() && !f0.trees.empty()
          ? f0.savedTrees.size() / f0.trees.size() : 0;
        size_t filled = donor.recordedDraws < capacity ? donor.recordedDraws
                                                       : capacity;
        if (filled > 0) {
          size_t cursor = donor.currentSampleNum % capacity;
          for (size_t i = 0; i < filled; ++i)
            pool.emplace_back(dc, static_cast<int>(
              (cursor + capacity - filled + i) % capacity));
        } else {
          pool.emplace_back(dc, -1);
        }
      }
      if (pool.empty()) errorMessage = "warm-start donor holds no samples";
    }

    size_t numChains = sampler.shape().numChains;
    std::vector<std::pair<size_t, int>> sampleMap;
    if (errorMessage == NULL) {
      sampleMap.resize(numChains);
      if (Rf_isNull(samplesExpr)) {
        // spread the chains across the pool, so many chains from one donor
        // draw overdispersed starts rather than the same forest
        for (size_t c = 0; c < numChains; ++c)
          sampleMap[c] = pool[(c * pool.size()) / numChains];
      } else if (!Rf_isInteger(samplesExpr) ||
                 static_cast<size_t>(Rf_xlength(samplesExpr)) != numChains) {
        errorMessage = "'samples' must be an integer vector, one per chain";
      } else {
        for (size_t c = 0; c < numChains && errorMessage == NULL; ++c) {
          int idx = INTEGER(samplesExpr)[c];
          if (idx < 1 || static_cast<size_t>(idx) > pool.size())
            errorMessage = "'samples' entries must index the donor pool";
          else
            sampleMap[c] = pool[static_cast<size_t>(idx) - 1];
        }
      }
    }

    // the snapshot that makes a refused install undoable allocates
    if (errorMessage == NULL) {
      bool altered = false;
      bartcore::WarmStartReport report;
      bartcore_bridge::CapturedError installError;
      captureExceptions(installError, [&]() {
        result = sampler.installForests(donor, sampleMap, currentPredictors,
                                        force, &altered, &report, &leaves,
                                        mapped ? &relabeling : nullptr);
      });
      if (installError.failed)
        errorMessage = "warm-start install failed: out of memory";
      if (!installError.failed && result == bartcore::WarmStartResult::ok) {
        LOGICAL(VECTOR_ELT(reportExpr, 1))[0] = altered;
        int* mean = INTEGER(VECTOR_ELT(reportExpr, 2));
        int* variance = INTEGER(VECTOR_ELT(reportExpr, 3));
        bool anyVariance = false;
        for (size_t c = 0; c < numChains; ++c) {
          int* counts = mean;
          for (const bartcore::WarmStartTreeCounts* from :
                 {&report.mean[c], &report.variance[c]}) {
            const size_t values[] = {from->offered, from->taken, from->moved,
                                     from->cutBack, from->sideDropped,
                                     from->singleLeaves};
            for (size_t k = 0; k < 6; ++k)
              counts[c + k * numChains] = static_cast<int>(values[k]);
            counts = variance;
          }
          anyVariance = anyVariance || report.variance[c].offered > 0;
        }
        if (!anyVariance) SET_VECTOR_ELT(reportExpr, 3, R_NilValue);
        LOGICAL(VECTOR_ELT(reportExpr, 4))[0] = report.fitsCold;
        INTEGER(VECTOR_ELT(reportExpr, 5))[0] =
          (report.slopesLeftBehind ? 1 : 0) |
          (report.slopesStartedAtZero ? 2 : 0);
        INTEGER(VECTOR_ELT(reportExpr, 6))[0] =
          report.dartStartedFresh ? 1 : report.dartLeftBehind ? 2 : 0;
        INTEGER(VECTOR_ELT(reportExpr, 7))[0] =
          report.varianceStartedFresh ? 1 : report.varianceLeftBehind ? 2 : 0;
      }
    }
  }
  {
    // free before a potential longjmp
    bartcore::SamplerStateData empty;
    std::swap(donor, empty);
    DonorMaps noMaps;
    std::swap(maps, noMaps);
    bartcore::DonorRelabeling noRelabeling;
    std::swap(relabeling, noRelabeling);
  }
  if (errorMessage != NULL) Rf_error("%s", errorMessage);
  switch (result) {
    case bartcore::WarmStartResult::ok:
      break;
    case bartcore::WarmStartResult::declined:
      return false;
    case bartcore::WarmStartResult::gridMismatch:
      Rf_error("this sampler does not support the warm-start donor's "
               "predictor structure (a categorical/continuous column "
               "mismatch, or a malformed donor cut grid); its trees cannot "
               "be remapped onto this cut grid");
    case bartcore::WarmStartResult::leafKindMismatch: {
      const char* kinds[] = {"constant", "linear", "gp"};
      bartcore::SamplerShape shape = sampler.shape();
      Rf_error("warm-start donor has %s leaves and this sampler %s ones",
               kinds[static_cast<int>(leaves.kind)],
               shape.usesFunctionLeaves ? "gp"
                 : shape.numLeafCovariates > 0 ? "linear" : "constant");
    }
    case bartcore::WarmStartResult::leafRowsMismatch:
      Rf_error("warm-start donor's gp leaves were fit to %d rows and this "
               "sampler holds %d", static_cast<int>(leaves.numObservations),
               static_cast<int>(sampler.shape().numObservations));
    case bartcore::WarmStartResult::leafBlockMismatch:
      Rf_error("malformed leaf parameters in warm-start donor");
    case bartcore::WarmStartResult::varianceMismatch:
      Rf_error("warm-start donor's variance trees cannot be installed on this "
               "sampler's data (a scale leaf is not positive and finite, or a "
               "flat tree failed to rebuild); the donor's variance surface is "
               "incompatible with this sampler, and nothing was installed");
    case bartcore::WarmStartResult::varianceSlotMismatch:
      Rf_error("warm-start donor's saved variance buffer does not hold the "
               "requested sample; a warm start from a saved sample installs "
               "that sample's own scale surface, and this donor's is missing "
               "or does not match its variance forest");
    case bartcore::WarmStartResult::shapeMismatch:
      Rf_error("warm-start donor is not shape-compatible with this sampler "
               "(number of forests or predictors differ, the donor's kept "
               "draws do not match its tree count, or its DART weights are "
               "not one per predictor)");
    case bartcore::WarmStartResult::rebuildFailed:
      Rf_error("warm-start donor's trees cannot be rebuilt on this sampler's "
               "data (a donor tree no longer routes onto the current "
               "predictors); nothing was installed");
    case bartcore::WarmStartResult::valueMismatch:
      Rf_error("warm-start donor holds a value this sampler cannot run from: "
               "sigma must be positive and finite, k not negative, the DART "
               "split weights finite, not negative and not all zero, the "
               "DART concentration positive and finite, and the response "
               "transform finite; nothing was installed");
  }
  return true;
}

// Column-major gather of the requested trees, plus the flags that decide
// which data.frame columns exist.
struct GatheredTrees {
  bool includeChain, includeSample, anyCategorical, anyMissing;
  size_t numSlopes;
  std::vector<int> chain, sample, tree, count, variable, missing;
  std::vector<double> value;
  // every categorical rule reports its mask decoded, one L/R per observed
  // category (value is NA); the R wrapper pads to the declared level count
  std::vector<std::string> directions;
  // one column per leaf covariate, NA on internal nodes
  std::vector<std::vector<double>> slopes;
};

// Walks the requested (chain, sample, tree) triples, flattening live trees
// or reading saved records, and appends one row per node. replayData, when
// non-null, re-routes its rows through each tree for the n column.
void gatherTrees(bartcore::SamplerBase& sampler, const size_t* chainIndices,
                 size_t numChainIndices, const size_t* sampleIndices,
                 size_t numSampleIndices, const size_t* treeIndices,
                 size_t numTreeIndices, bool useSaved,
                 const bartcore::PredictorSource* replaySource,
                 size_t replayNumRows, size_t forestIndex,
                 GatheredTrees& out) {
  const bartcore::ColumnStore& store(sampler.data());

  std::vector<bartcore::FlatNode> liveNodes;
  std::vector<double> liveSlopes;
  std::vector<std::uint64_t> liveMasks;
  std::vector<std::uint32_t> counts;
  std::vector<size_t> replayIndices(replayNumRows);
  // one reader set for every tree replayed: a dense replay source resolves to
  // its columns' pointers, a sparse one lays its rank bitmaps down once
  bartcore::PredictorSourceColumns replayColumns(
    replaySource != NULL ? *replaySource : bartcore::PredictorSource{},
    store.types.data());
  std::string directionsScratch;
  bool functionLeaves = sampler.shape().usesFunctionLeaves;
  // the mask side channel exists only for pooled columns (past 63 levels)
  bool anyPooled = false;
  for (size_t j = 0; j < store.numPredictors; ++j)
    if (store.columnIsPooled(j)) { anyPooled = true; break; }

  for (size_t i = 0; i < numChainIndices; ++i) {
    size_t chainNum = chainIndices[i];
    for (size_t j = 0; j < numSampleIndices; ++j) {
      size_t sampleNum = useSaved ? sampleIndices[j] : 0;
      // the reported sample number is the DRAW, the read is of the slot
      // holding it
      size_t slot = useSaved ? sampler.savedSlotForDraw(sampleNum) : 0;
      for (size_t k = 0; k < numTreeIndices; ++k) {
        size_t treeNum = treeIndices[k];

        const std::vector<bartcore::FlatNode>* nodes;
        const std::vector<double>* slopes = NULL;
        const std::vector<std::uint64_t>* masks = NULL;
        if (useSaved) {
          nodes = &sampler.savedTree(chainNum, slot, treeNum, forestIndex);
          if (out.numSlopes > 0)
            slopes = &sampler.savedTreeSlopes(chainNum, slot, treeNum,
                                              forestIndex);
          if (anyPooled)
            masks = &sampler.savedTreeMasks(chainNum, slot, treeNum,
                                            forestIndex);
        } else {
          sampler.flattenTree(chainNum, treeNum, liveNodes, counts,
                              out.numSlopes > 0 ? &liveSlopes : NULL,
                              anyPooled ? &liveMasks : NULL, forestIndex);
          nodes = &liveNodes;
          if (out.numSlopes > 0) slopes = &liveSlopes;
          if (anyPooled) masks = &liveMasks;
        }
        if (replaySource != NULL) {
          counts.resize(nodes->size());
          for (size_t l = 0; l < replayNumRows; ++l) replayIndices[l] = l;
          bartcore::countFlatObservationsBelow(
            nodes->data(), replayColumns, replayIndices.data(), 0,
            replayNumRows, counts.data(), masks != NULL ? masks->data() : NULL);
        } else if (useSaved) {
          // saved trees carry no counts; a null replay source (a sparse or
          // absent creation spec) leaves the n column zeroed rather than
          // reading whichever tree last filled the shared scratch
          counts.assign(nodes->size(), 0);
        }

        size_t leafNum = 0;
        for (size_t l = 0; l < nodes->size(); ++l) {
          out.chain.push_back(static_cast<int>(chainNum + 1));
          out.sample.push_back(static_cast<int>(sampleNum + 1));
          out.tree.push_back(static_cast<int>(treeNum + 1));
          out.count.push_back(static_cast<int>(counts[l]));
          const bartcore::FlatNode& node((*nodes)[l]);
          out.variable.push_back(
            node.variable >= 0 ? node.variable + 1 : node.variable);
          bool isCategoricalRule =
            node.variable >= 0 &&
            store.splitsBySubset(static_cast<size_t>(node.variable));
          // a categorical rule's payload is a mask, not a data value; the
          // directions column carries its decode and its value is NA
          out.value.push_back(
            isCategoricalRule ||
                (functionLeaves && node.variable == bartcore::invalidVariable)
              ? NA_REAL : node.value);
          if (out.anyCategorical) {
            if (isCategoricalRule) {
              size_t variable = static_cast<size_t>(node.variable);
              directionsScratch.clear();
              if (store.columnIsPooled(variable)) {
                const std::uint64_t* words = masks->data() + node.maskOffset;
                for (std::uint32_t c = 0; c < store.categoryCounts[variable];
                     ++c)
                  directionsScratch.push_back(
                    bartcore::maskTestBit(words, c) ? 'R' : 'L');
              } else {
                for (std::uint32_t c = 0; c < store.categoryCounts[variable];
                     ++c)
                  directionsScratch.push_back(
                    ((node.mask >> c) & 1u) != 0 ? 'R' : 'L');
              }
              out.directions.push_back(directionsScratch);
            } else {
              out.directions.push_back(std::string());
            }
          }
          if (out.anyMissing)
            out.missing.push_back(
              node.variable >= 0 &&
                  store.hasMissing[static_cast<size_t>(node.variable)]
                ? static_cast<int>(node.flags & bartcore::flatMissingGoesRight)
                : NA_INTEGER);
          if (out.numSlopes > 0) {
            bool isLeaf = node.variable == bartcore::invalidVariable;
            for (size_t s = 0; s < out.numSlopes; ++s)
              out.slopes[s].push_back(
                isLeaf ? (*slopes)[leafNum * out.numSlopes + s] : NA_REAL);
            if (isLeaf) ++leafNum;
          }
        }
      }
    }
  }
}

// Appends an integer or numeric column to the data frame under
// construction, copying from the gathered vector.
template <typename T>
void emitTreeColumn(SEXP resultExpr, SEXP namesExpr, R_xlen_t columnNum,
                    const char* name, const std::vector<T>& column) {
  R_xlen_t length = static_cast<R_xlen_t>(column.size());
  if constexpr (std::is_same_v<T, int>) {
    SET_VECTOR_ELT(resultExpr, columnNum, Rf_allocVector(INTSXP, length));
    // an empty selection gathers no rows and holds no block to read: memcpy
    // is undefined on a null source even for zero bytes
    if (length != 0)
      std::memcpy(INTEGER(VECTOR_ELT(resultExpr, columnNum)), column.data(),
                  column.size() * sizeof(int));
  } else {
    SET_VECTOR_ELT(resultExpr, columnNum, Rf_allocVector(REALSXP, length));
    if (length != 0)
      std::memcpy(REAL(VECTOR_ELT(resultExpr, columnNum)), column.data(),
                  column.size() * sizeof(double));
  }
  SET_STRING_ELT(namesExpr, columnNum, Rf_mkChar(name));
}

// Builds the R-visible getTrees data.frame from a gather: ([chain,] [sample,]
// tree, n, var, value[, directions][, missing][, beta.*]).
SEXP emitTreeDataFrame(const GatheredTrees& gathered) {
  R_xlen_t totalNumNodes = static_cast<R_xlen_t>(gathered.value.size());
  R_xlen_t numColumns = 4 + (gathered.includeChain ? 1 : 0) +
                        (gathered.includeSample ? 1 : 0) +
                        (gathered.anyCategorical ? 1 : 0) +
                        (gathered.anyMissing ? 1 : 0) +
                        static_cast<R_xlen_t>(gathered.numSlopes);

  SEXP resultExpr = PROTECT(Rf_allocVector(VECSXP, numColumns));
  SEXP namesExpr = PROTECT(Rf_allocVector(STRSXP, numColumns));

  R_xlen_t columnNum = 0;
  if (gathered.includeChain)
    emitTreeColumn(resultExpr, namesExpr, columnNum++, "chain",
                   gathered.chain);
  if (gathered.includeSample)
    emitTreeColumn(resultExpr, namesExpr, columnNum++, "sample",
                   gathered.sample);
  emitTreeColumn(resultExpr, namesExpr, columnNum++, "tree", gathered.tree);
  emitTreeColumn(resultExpr, namesExpr, columnNum++, "n", gathered.count);
  emitTreeColumn(resultExpr, namesExpr, columnNum++, "var", gathered.variable);
  emitTreeColumn(resultExpr, namesExpr, columnNum++, "value", gathered.value);
  if (gathered.anyCategorical) {
    SET_VECTOR_ELT(resultExpr, columnNum,
                   Rf_allocVector(STRSXP, totalNumNodes));
    SET_STRING_ELT(namesExpr, columnNum, Rf_mkChar("directions"));
    SEXP directionsExpr = VECTOR_ELT(resultExpr, columnNum);
    for (R_xlen_t l = 0; l < totalNumNodes; ++l)
      SET_STRING_ELT(directionsExpr, l,
                     gathered.directions[static_cast<size_t>(l)].empty()
                       ? NA_STRING
                       : Rf_mkChar(gathered.directions[static_cast<size_t>(l)]
                                     .c_str()));
    ++columnNum;
  }
  if (gathered.anyMissing)
    emitTreeColumn(resultExpr, namesExpr, columnNum++, "missing",
                   gathered.missing);
  // generically named here; the R wrapper renames to beta.<column name>
  for (size_t s = 0; s < gathered.numSlopes; ++s) {
    char slopeName[32];
    snprintf(slopeName, sizeof(slopeName), "beta.%lu",
             static_cast<unsigned long>(s + 1));
    emitTreeColumn(resultExpr, namesExpr, columnNum++, slopeName,
                   gathered.slopes[s]);
  }

  Rf_setAttrib(resultExpr, R_NamesSymbol, namesExpr);

  SEXP rowNamesExpr = PROTECT(Rf_allocVector(STRSXP, totalNumNodes));
  char buffer[32];
  for (R_xlen_t l = 0; l < totalNumNodes; ++l) {
    snprintf(buffer, sizeof(buffer), "%ld", static_cast<long>(l + 1));
    SET_STRING_ELT(rowNamesExpr, l, Rf_mkChar(buffer));
  }
  Rf_setAttrib(resultExpr, R_RowNamesSymbol, rowNamesExpr);

  SEXP classExpr = PROTECT(Rf_mkString("data.frame"));
  Rf_setAttrib(resultExpr, R_ClassSymbol, classExpr);

  UNPROTECT(4);
  return resultExpr;
}

// A data.frame of tree structure in the R-visible getTrees format: pre-order
// rows of ([chain,] [sample,] tree, n, var, value), var 1-based with -1
// marking leaves, an ordinal rule's value its cut point, leaf values on the
// engine's internal response scale. A categorical rule carries no data value:
// its value is NA and a 'directions' character column - present whenever the
// store has any categorical column - carries one L/R per observed category
// (NA on ordinal rules and leaves; the R wrapper pads to the declared level
// count). When any predictor contains missing values a 'missing' integer
// column reports each rule's missing direction (0 left, 1 right; NA on leaves
// and on columns without missing values). Saved trees replay the training
// predictors for n unless newdata is supplied; live trees report their own
// counts. Validates, gathers, and emits, in that order.
SEXP getTrees(bartcore::SamplerBase& sampler, const size_t* chainIndices,
              size_t numChainIndices, const size_t* sampleIndices,
              size_t numSampleIndices, const size_t* treeIndices,
              size_t numTreeIndices, bool useLiveTrees,
              const bartcore::PredictorSource* newdata, size_t newdataNumRows,
              const double* trainingReplay, size_t trainingReplayNumRows,
              size_t forestIndex, const char* caller) {
  const bartcore::ColumnStore& store(sampler.data());
  bartcore::SamplerShape shape = sampler.shape();

  bool useSaved = shape.savedTreeCapacity > 0 && !useLiveTrees;
  if (!useSaved) numSampleIndices = 1;
  if (useSaved) refuseEmptyTreeStore(sampler, caller);

  for (size_t i = 0; i < numChainIndices; ++i) {
    if (chainIndices[i] >= shape.numChains)
      Rf_error("%s: chain number out of range", caller);
  }
  if (useSaved) {
    // sample numbers address RECORDED DRAWS, oldest first, not store slots
    for (size_t i = 0; i < numSampleIndices; ++i) {
      if (sampleIndices[i] >= shape.numSavedDraws)
        Rf_error("%s: sample number out of range", caller);
    }
  }
  for (size_t i = 0; i < numTreeIndices; ++i) {
    if (treeIndices[i] >= sampler.numTreesInForest(forestIndex))
      Rf_error("%s: tree number out of range", caller);
  }

  // saved trees carry no counts of their own and replay the training rows the
  // caller supplies (the engine keeps no matrix); newdata replays its rows
  // through live and saved trees alike
  const bartcore::PredictorSource* replaySource = NULL;
  size_t replayNumRows = 0;
  bartcore::PredictorSource trainingView;
  if (newdata != NULL) {
    replaySource = newdata;
    replayNumRows = newdataNumRows;
  } else if (useSaved && trainingReplay != NULL) {
    trainingView = bartcore::densePredictorSource(
      trainingReplay, trainingReplayNumRows, store.numPredictors);
    replaySource = &trainingView;
    replayNumRows = trainingReplayNumRows;
  }

  bool anyMissing = false, anyCategorical = false;
  for (size_t j = 0; j < store.numPredictors; ++j) {
    if (store.hasMissing[j]) anyMissing = true;
    if (store.splitsBySubset(j)) anyCategorical = true;
  }

  // function-valued (gp) leaves report no per-leaf coefficients - the
  // function rides prediction only - and their leaves' values print NA
  // (a whole function per row does not fit a data frame)
  size_t numSlopes = shape.usesFunctionLeaves ? 0 : shape.numLeafCovariates;

  GatheredTrees gathered{shape.numChains > 1, useSaved,
                         anyCategorical, anyMissing, numSlopes,
                         {}, {}, {}, {}, {}, {}, {}, {}, {}};
  gathered.slopes.resize(numSlopes);
  gatherTrees(sampler, chainIndices, numChainIndices, sampleIndices,
              numSampleIndices, treeIndices, numTreeIndices, useSaved,
              replaySource, replayNumRows, forestIndex, gathered);

  return emitTreeDataFrame(gathered);
}

} // namespace bartcore_bridge
