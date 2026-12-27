#include "bridge_core.hpp"

#include <algorithm>   // max, min
#include <cstring>     // memcpy
#include <type_traits> // is_trivially_destructible_v

using std::size_t;

namespace bartcore_bridge {

const double* adoptVector(std::vector<double>& owned, const double* values,
                          std::size_t count) {
  if (values == NULL) return NULL;
  if (owned.size() != count) owned.resize(count);
  if (count == 0)
    // a vector that never held a value has no storage, and so no address
    owned.reserve(1);
  else
    std::memcpy(owned.data(), values, count * sizeof(double));
  return owned.data();
}

void refuseCallbackFailure(BartcoreHolder& holder,
                           const bartcore::CallbackStop& stop) {
  const bool fromHook =
    stop.source == bartcore::CallbackStop::Source::sweepHook;
  const char* const name = fromHook ? "sweep hook" : "draw callback";
  const unsigned long chain = static_cast<unsigned long>(stop.chainIndex + 1);
  const std::exception_ptr thrown =
    fromHook ? holder.sweepHook.guard.thrown(stop.chainIndex)
             : holder.drawHook.guard.thrown(stop.chainIndex);
  holder.sweepHook.guard.release();
  holder.drawHook.guard.release();
  if (thrown == nullptr)
    refuse(DBARTS_CALLBACK_FAILED, "the %s for chain %lu returned %d", name,
           chain, stop.value);
  try {
    std::rethrow_exception(thrown);
  } catch (const std::exception& error) {
    refuse(DBARTS_CALLBACK_FAILED, "the %s for chain %lu threw: %s", name,
           chain, error.what());
  } catch (...) {
    refuse(DBARTS_CALLBACK_FAILED,
           "the %s for chain %lu threw: an exception not derived from "
           "std::exception",
           name, chain);
  }
}

static_assert(std::is_trivially_destructible_v<bartcore::SlowCountTally> &&
                std::is_trivially_destructible_v<bartcore::KDivergenceReport>,
              "a jump out of R's warning passes over these");

bool slowCountWarningDue(BartcoreHolder& holder,
                         bartcore::SlowCountTally& tally) noexcept {
  if (holder.slowCountWarned) return false;
  tally = holder.sampler->slowCountTally();
  holder.slowCountWarned = tally.slowCounts > 0;
  return holder.slowCountWarned;
}

bool kDivergenceWarningDue(BartcoreHolder& holder,
                           bartcore::KDivergenceReport& report) noexcept {
  report = holder.sampler->kDivergence();
  if (report.numChains == 0 ||
      (holder.kDivergenceWarned &&
       holder.kDivergenceRevision == report.priorRevision))
    return false;
  holder.kDivergenceWarned = true;
  holder.kDivergenceRevision = report.priorRevision;
  return true;
}

bool closeCallWarningDue(BartcoreHolder& holder,
                         std::uint64_t& closeCalls) noexcept {
  if (holder.closeCallsWarned) return false;
  closeCalls = totalCloseCalls(*holder.sampler);
  holder.closeCallsWarned = closeCalls > 0;
  return holder.closeCallsWarned;
}

std::uint64_t totalCloseCalls(const bartcore::SamplerBase& sampler) noexcept {
  std::uint64_t total = 0;
  for (size_t c = 0; c < sampler.shape().numChains; ++c)
    total += sampler.latentStepCounts(c).closeCalls;
  return total;
}

const char* const categoricalTestMessage =
  "categorical test predictors must hold existing category codes";
const char* const orderedFactorTestMessage =
  "ordered factor test predictors must hold existing level codes";

ParsedCscCodes parsedCscCodes(const int* columnPointers, const double* values,
                              std::int32_t source) {
  size_t k = static_cast<size_t>(~source);
  size_t begin = static_cast<size_t>(columnPointers[k]);
  return { values + begin,
           static_cast<size_t>(columnPointers[k + 1]) - begin };
}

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
      refuse(DBARTS_INVALID_ARGUMENT, "%s", message);
  }
}

// A whole-model mutation (setModel) reprices only forest 0: Chain::setModel's
// prior installation touches forests_[0] alone, so on a multi-forest sampler
// the other forests would keep a leaf scale against an uncalibrated prior.
// A whole-data mutation (setData) replaces every forest, and a coupling that
// owns its counts (CountsCoupling, the multinomial softmax) takes it
// with the new rows' counts; it is refused on any other coupling of several
// forests (BCF) because each forest's amplitude basis is COPIED at the width
// and observation count it was installed at, and combinedFits, the
// reparameterization and the amplitude conditional all index it per row, so
// a replacement that grew n would over-read every basis and a fixed-n one
// would silently re-pair the old bases with new rows - a lifted refusal must
// take the bases in the same call. setForestBasis, the one supported basis
// swap, routes through the combiner and stays allowed.
bool isMultiForest(const bartcore::SamplerBase& sampler) {
  return sampler.shape().numForests >= 2;
}

void refuseMultiForestMutation(const bartcore::SamplerBase& sampler,
                               const char* caller) {
  if (!bartcore_bridge::isMultiForest(sampler)) return;
  refuse(DBARTS_UNSUPPORTED,
         "%s: a multi-forest sampler fixes its data at creation; make a "
         "new sampler instead", caller);
}

// installForests reassembles each chain's trees from a saved slot but takes
// hasAmplitudes/amplitudes/amplitudeVariances off the donor's LIVE chain
// state, so a slot-sourced multi-forest install pairs one draw's forests with
// another's glue. Nothing covers the result: no R test, no component pin above
// one forest, no equivalence scenario, no calibration evidence. The K-forest
// softmax is caught here too, having no coverage of its own either.
// growForestFromRoot composes through the combiner inside its own sweep -
// drawForestGlue, formForestResponse and drawGlue, the same calls run() makes -
// and its two-forest branch is exercised from R
// (test-prior-init-composed-distribution.R) and pinned in tests/cpp.
void refuseMultiForestWarmStart(const bartcore::SamplerBase& sampler,
                                const char* caller) {
  size_t numForests = sampler.shape().numForests;
  if (numForests < 2) return;
  refuse(DBARTS_UNSUPPORTED,
         "%s: a multi-forest sampler (%lu forests) has no tested warm "
         "start from a donor; draw from the prior or grow from the root "
         "instead", caller, static_cast<unsigned long>(numForests));
}

// The response, offset and weight conduits are one rule under three names. The
// coupling must re-derive every per-forest residual AND precision from y and w
// each sweep, and the response transform must stay where the per-forest leaf
// calibrations were stated against it: updateScale = TRUE would re-anchor it
// while both forests keep the old calibration, silently decalibrating them. NA
// is not FALSE here. The offset conduit is the response-side swap under a
// different pointer (for a gaussian response setOffset(yBuild - yNew, FALSE)
// re-maps through the pinned transform exactly as setResponse(yNew, FALSE)
// does), so it carries both conditions; a coupling that does not opt in has no
// offset semantics at all, since the K-forest softmax is invariant to a common
// per-observation shift. Weights carry no scale - setWeights never moves the
// transform, and BCF's scaledResponseSd is unweighted - so only the opt-in half
// applies to them, unless the call also asks for the transform to be
// re-derived over the rows the weights leave in.
bool responseConduitIsFixed(const bartcore::SamplerShape& shape) {
  return shape.numForests >= 2 && !shape.supportsResponseMutation;
}

void refuseMultiForestResponseMutation(const bartcore::SamplerBase& sampler,
                                       const char* caller,
                                       ResponseConduit conduit,
                                       int updateScale) {
  bartcore::SamplerShape shape = sampler.shape();
  const bool ownsCounts = sampler.capabilities().countsCoupling != nullptr;
  bool scaleHalfOnly = conduit == ResponseConduit::activeRows ||
                       (conduit == ResponseConduit::weights && ownsCounts);
  if (!scaleHalfOnly && responseConduitIsFixed(shape)) {
    // A coupling that owns its response as a count matrix does not fix it at
    // creation - it swaps through its own entry - so naming the channel is the
    // whole repair. The offset conduit names the other half: a flat offset
    // really is inert under a softmax, but an n x K one is not, and it has its
    // own entry too.
    if (ownsCounts) {
      if (conduit == ResponseConduit::offset)
        refuse(DBARTS_UNSUPPORTED,
               "%s: this sampler's offset is its n x K category matrix, "
               "which a flat offset cannot express; write it through the "
               "category offset channel", caller);
      refuse(DBARTS_UNSUPPORTED,
             "%s: this sampler's response is its n x K count matrix; replace "
             "it through the counts channel", caller);
    }
    const char* fixed = "fixes its response at creation";
    if (conduit == ResponseConduit::offset) fixed = "carries no offset";
    else if (conduit == ResponseConduit::weights)
      fixed = "fixes its case weights at creation";
    refuse(DBARTS_UNSUPPORTED,
           "%s: this multi-forest sampler %s; make a new sampler instead",
           caller, fixed);
  }
  // the K-forest softmax has no response scale to move, so its mask and its
  // case weights take the request and derive nothing
  bool rowsOnCounts = scaleHalfOnly && ownsCounts;
  if (shape.numForests >= 2 && updateScale != 0 && !rowsOnCounts) {
    const char* what = "a response swap";
    if (conduit == ResponseConduit::offset) what = "an offset swap";
    else if (conduit == ResponseConduit::weights) what = "a case-weight swap";
    else if (conduit == ResponseConduit::activeRows)
      what = "an active-row mask";
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: a multi-forest sampler supports %s only with "
           "updateScale = FALSE, which pins the response transform its "
           "per-forest leaf calibrations are stated against", caller, what);
  }
}

bool holdsSavedGPDraws(const bartcore::SamplerShape& shape) {
  return shape.usesFunctionLeaves && shape.numSavedDraws > 0;
}

// updateScale re-derives the transform of a response that has units (gaussian,
// Student-t and aft its range, nbinom its center) and derives nothing for one
// without, so it moves no saved draw there.
static bool hasResponseUnits(const bartcore::SamplerShape& shape) {
  return shape.facts().units != bartcore::ResponseUnits::none;
}

void refuseSavedGPDrawReanchor(const bartcore::SamplerBase& sampler,
                               const char* caller, int updateScale) {
  if (updateScale == 0) return;
  bartcore::SamplerShape shape = sampler.shape();
  if (!holdsSavedGPDraws(shape) || !hasResponseUnits(shape)) return;
  refuse(DBARTS_INVALID_ARGUMENT,
         "%s: 'updateScale' cannot be TRUE for a sampler with gp leaves "
         "that holds saved draws: re-derive the scale during burn-in, "
         "before draws are saved (burn-in sweeps, or keepTrees off until "
         "the scale is fixed), or make a new sampler", caller);
}

void refuseChainOffsetRederivation(const bartcore::SamplerBase& sampler,
                                   const char* caller, int updateScale) {
  if (updateScale == 0 || !hasResponseUnits(sampler.shape()) ||
      !sampler.chainsHoldOwnOffsets())
    return;
  refuse(DBARTS_INVALID_ARGUMENT,
         "%s: 'updateScale' cannot be TRUE while chains hold offsets their "
         "sweep hook wrote, since no one response transform fits chains on "
         "their own offsets; set a sampler-wide offset first, or pass "
         "updateScale = FALSE", caller);
}

void refuseCountOverCap(const char* caller, const char* family,
                        const char* what, const char* reason) {
  refuse(DBARTS_INVALID_ARGUMENT,
         "%s: family \"%s\" requires %s no larger than %.0f; %s", caller,
         family, what, bartcore::maximumCount, reason);
}

void refuseCountOverCapAs(const char* caller, const char* family,
                          const char* what, const char* other) {
  refuse(DBARTS_INVALID_ARGUMENT,
         "%s: family \"%s\" requires %s no larger than %.0f, as %s does",
         caller, family, what, bartcore::maximumCount, other);
}

void refuseWeightedCountsOverCap(const char* caller, const double* weights,
                                 const double* y, size_t numObservations,
                                 double shape, bool drawsShape) {
  if (weights == NULL || y == NULL) return;
  const double r = drawsShape ? bartcore::NBShapePrior::costBound() : shape;
  for (size_t i = 0; i < numObservations; ++i)
    if (weights[i] > 1.0 && weights[i] * (y[i] + r) > bartcore::maximumCount)
      refuseCountOverCap(caller, "nbinom", "'weights' times (y + r)",
                         "each unit of a count is a Polya-Gamma draw per "
                         "sweep");
}

void refuseTrialsOverCap(const char* caller, const double* trials,
                         size_t numObservations) {
  for (size_t i = 0; i < numObservations; ++i)
    if (trials[i] > bartcore::maximumCount)
      refuseCountOverCap(caller, "logistic", "the trials",
                         "each trial is a Polya-Gamma draw per sweep");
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

void refuseBinomialResponseSwap(const bartcore::SamplerBase& sampler,
                                const char* caller) {
  if (sampler.capabilities().binomialCounts == nullptr) return;
  refuse(DBARTS_UNSUPPORTED,
         "%s: its response is the n x 2 count pair of successes and "
         "failures, which this entry, taking one vector, does not read; "
         "pass the pair, or the successes against the trials held, to the "
         "R sampler's $setResponse, or make a new sampler", caller);
}

int familyCodeOf(bartcore::ResponseKind kind) {
  switch (kind) {
  case bartcore::ResponseKind::gaussian: return DBARTS_FAMILY_GAUSSIAN;
  case bartcore::ResponseKind::studentT: return DBARTS_FAMILY_STUDENT;
  case bartcore::ResponseKind::probit: return DBARTS_FAMILY_PROBIT;
  case bartcore::ResponseKind::logistic: return DBARTS_FAMILY_LOGISTIC;
  case bartcore::ResponseKind::aft: return DBARTS_FAMILY_AFT;
  case bartcore::ResponseKind::ordinal: return DBARTS_FAMILY_ORDINAL;
  case bartcore::ResponseKind::nbinom: return DBARTS_FAMILY_NBINOM;
  case bartcore::ResponseKind::multinomial: return DBARTS_FAMILY_MULTINOMIAL;
  }
  return DBARTS_FAMILY_GAUSSIAN; // unreached: the switch above is total
}

void SamplerFacts::read(const bartcore::SamplerBase& sampler) {
  const bartcore::SamplerShape shape = sampler.shape();
  info.numObservations = shape.numObservations;
  info.numPredictors = shape.numPredictors;
  info.numTestObservations = shape.numTestObservations;
  info.numChains = shape.numChains;
  info.numForests = shape.numForests;
  info.numSavedSamples = shape.numSavedDraws;
  info.numFittedValuesPerObservation = shape.numReportedLocations;
  info.numVariableCountForests = shape.numVariableCountForests;
  // a Student-t sampler's family is reported gaussian, its errors in a field of
  // their own
  info.family = familyCodeOf(shape.responseKind);
  if (info.family == DBARTS_FAMILY_STUDENT) info.family = DBARTS_FAMILY_GAUSSIAN;
  info.kIsSampled = shape.kIsSampled;
  info.usesDart = shape.usesDart;
  info.usesVarianceForest = sampler.capabilities().varianceForest != nullptr;
  info.usesStudentResidual = shape.facts().carriesResidualDf;
  forests.resize(shape.numForests);
  for (size_t f = 0; f < shape.numForests; ++f)
    forests[f].numTrees = sampler.numTreesInForest(f);
}

void enforceBinaryWeightPolicy(bartcore::ResponseKind kind,
                               const double* weights,
                               size_t numObservations, const char* caller) {
  if (weights == NULL) return;
  switch (kind) {
  // a value past this scan fits silently rather than erroring, and !(w >= 0.0)
  // catches NaN
  case bartcore::ResponseKind::gaussian:
  case bartcore::ResponseKind::studentT:
    if (!allWithin(weights, numObservations, 0.0,
                   std::numeric_limits<double>::max()))
      refuse(DBARTS_INVALID_ARGUMENT,
             "gaussian case weights must be finite and non-negative: a "
             "weight is a precision multiplier, sd_i = sigma / sqrt(w_i)");
    break;
  case bartcore::ResponseKind::probit:
    for (size_t i = 0; i < numObservations; ++i)
      if (weights[i] != 0.0 && weights[i] != 1.0)
        refuse(DBARTS_INVALID_ARGUMENT,
               "probit models do not support weights other than 0 and 1, "
               "which mark rows in and out of the likelihood: a weighted "
               "probit has no tractable latent-variable form, and weighted "
               "binary regression is family = \"logistic\"");
    break;
  case bartcore::ResponseKind::ordinal:
    for (size_t i = 0; i < numObservations; ++i)
      if (weights[i] != 0.0 && weights[i] != 1.0)
        refuse(DBARTS_INVALID_ARGUMENT,
               "ordinal models do not support weights other than 0 and 1, "
               "which mark rows in and out of the likelihood: a weighted "
               "truncated-normal latent likelihood is not a coherent "
               "model");
    break;
  case bartcore::ResponseKind::logistic:
    for (size_t i = 0; i < numObservations; ++i) {
      if (!(weights[i] >= 0.0) || !std::isfinite(weights[i]))
        refuse(DBARTS_INVALID_ARGUMENT,
               "logistic weights are observation counts and must be finite "
               "and non-negative");
      if (weights[i] > bartcore::maximumCount)
        refuseCountOverCap(caller, "logistic", "'weights'",
                           "each unit of a count is a Polya-Gamma draw per "
                           "sweep");
    }
    break;
  // the product with the count is capped where y is known
  case bartcore::ResponseKind::nbinom:
    for (size_t i = 0; i < numObservations; ++i)
      if (!(weights[i] >= 0.0) || !std::isfinite(weights[i]) ||
          weights[i] != std::floor(weights[i]))
        refuse(DBARTS_INVALID_ARGUMENT,
               "nbinom weights are observation counts and must be "
               "non-negative whole numbers; an exposure belongs in the "
               "offset as a log-exposure term");
    break;
  // aft takes no weights, which its callers refuse in their own words, and a
  // multinomial's meet enforceMultinomialWeightPolicy, with its trials
  case bartcore::ResponseKind::aft:
  case bartcore::ResponseKind::multinomial:
    break;
  }
}

void refuseBinaryWeightChange(const bartcore::SamplerBase& sampler) {
  if (sampler.shape().facts().weights != bartcore::WeightsMeaning::none) return;
  refuse(DBARTS_UNSUPPORTED,
         "aft (survival) models do not support case weights, so no "
         "weighted likelihood can be set after creation");
}

// Latents drawn against an out-of-support y are silently garbage (a non-0/1 y
// drives probit latents into the hundreds), and an nbinom count of 1e9 can ask
// for as many draws at its row on every sweep. A multinomial sampler's counts
// are held to theirs as they are parsed, and every conduit of one response
// vector refuses that sampler ahead of this.
void validateResponseSupport(bartcore::ResponseKind kind,
                             size_t numCategories, const double* y,
                             size_t numObservations, const char* caller,
                             const double* trials) {
  if (y == NULL) return;
  const bartcore::ResponseFacts& facts = bartcore::responseFacts(kind);
  if (facts.takesTrials && trials != NULL) {
    for (size_t i = 0; i < numObservations; ++i)
      if (!(y[i] >= 0.0 && y[i] <= trials[i]) || y[i] != std::floor(y[i]))
        refuse(DBARTS_INVALID_ARGUMENT,
               "%s: a binomial response's successes must be whole numbers "
               "from 0 to the row's trials", caller);
    return;
  }
  switch (facts.support) {
  case bartcore::ResponseSupport::binary:
    for (size_t i = 0; i < numObservations; ++i)
      if (y[i] != 0.0 && y[i] != 1.0)
        refuse(DBARTS_INVALID_ARGUMENT,
               "%s: a binary (probit/logistic) response must be coded 0 or "
               "1; fit family = \"gaussian\" for a continuous response",
               caller);
    break;
  case bartcore::ResponseSupport::categoryIndex:
    for (size_t i = 0; i < numObservations; ++i)
      if (!std::isfinite(y[i]) || y[i] != std::floor(y[i]) || y[i] < 1.0 ||
          y[i] > static_cast<double>(numCategories))
        refuse(DBARTS_INVALID_ARGUMENT,
               "%s: an ordinal response must be an integer category index "
               "in [1, %lu], the coding fixed when the sampler was created; "
               "make a new sampler to change the category set", caller,
               static_cast<unsigned long>(numCategories));
    break;
  case bartcore::ResponseSupport::count:
    for (size_t i = 0; i < numObservations; ++i) {
      if (!std::isfinite(y[i]) || y[i] < 0.0 || y[i] != std::floor(y[i]))
        refuse(DBARTS_INVALID_ARGUMENT,
               "%s: family \"nbinom\" requires a non-negative integer "
               "(count) response", caller);
      if (y[i] > bartcore::maximumCount)
        refuseCountOverCap(caller, "nbinom", "counts",
                           "the time a fit takes grows with its counts");
    }
    break;
  // Every enumerator is listed and there is no default arm: a support added
  // without one would get NO validation, and with it the garbage and the cost
  // above, so it must fail the build instead.
  case bartcore::ResponseSupport::real:
  case bartcore::ResponseSupport::categoryCounts:
    break;
  }
}

const char* const categoryOffsetRequiredMessage =
  "this sampler carries an n x K category offset, and the predicted rows are "
  "not its rows, so their offset cannot be inferred; pass one per predicted "
  "row (an all-zero matrix for the offset-free surface)";
const char* const categoryOffsetNotFiniteMessage =
  "requires every category offset entry to be finite";

bool allWithin(const double* values, size_t count, double lower,
               double upper) {
  // four at a time without a branch among them, which gcc vectorizes at -O2
  size_t i = 0;
  for (; i + 4 <= count; i += 4) {
    int outside = 0;
    for (size_t k = 0; k < 4; ++k)
      outside |= !((values[i + k] >= lower) & (values[i + k] <= upper));
    if (outside) return false;
  }
  for (; i < count; ++i)
    if (!(values[i] >= lower && values[i] <= upper)) return false;
  return true;
}

void refuseNonFinite(const double* values, size_t count, const char* caller,
                     const char* what) {
  if (values == NULL) return;
  constexpr double largest = std::numeric_limits<double>::max();
  if (!allWithin(values, count, -largest, largest))
    refuse(DBARTS_INVALID_ARGUMENT, "%s: %s contains non-finite values",
           caller, what);
}

void refuseNaN(const double* values, size_t count, const char* caller,
               const char* what) {
  if (values == NULL) return;
  for (size_t i = 0; i < count; ++i)
    if (std::isnan(values[i]))
      refuse(DBARTS_INVALID_ARGUMENT, "%s: %s contains NaN values", caller,
             what);
}

void refuseSwappedResponse(const bartcore::SamplerBase& sampler,
                           const double* y, const char* caller) {
  bartcore::SamplerShape shape = sampler.shape();
  // support before install: the engine's next latent draw consumes y
  refuseNonFinite(y, shape.numObservations, caller, "response");
  validateResponseSupport(shape.responseKind, shape.numOrdinalThresholds + 1,
                          y, shape.numObservations, caller);
  if (const bartcore::ShapeControl* control = sampler.capabilities().shape)
    refuseWeightedCountsOverCap(caller, sampler.weights(), y,
                                shape.numObservations,
                                control->shapeParameter(0), shape.drawsShape);
}

bool testFitsAreUndefined(const bartcore::SamplerBase& sampler) {
  bartcore::SamplerShape shape = sampler.shape();
  return shape.numForests >= 2 && !shape.testFitsAreDefined;
}

void refuseUndefinedTestFits(const bartcore::SamplerBase& sampler,
                             const char* caller) {
  if (!testFitsAreUndefined(sampler)) return;
  refuse(DBARTS_UNSUPPORTED,
         "%s: a sampler of several forests has no combined fit at rows other "
         "than its own; replay the forests separately with $predictForests "
         "and recombine them instead",
         caller);
}

void refuseEmptyTreeStore(const bartcore::SamplerBase& sampler,
                          const char* caller) {
  bartcore::SamplerShape shape = sampler.shape();
  if (shape.savedTreeCapacity > 0 && shape.numSavedDraws == 0)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: the saved-tree store holds no recorded draws; run the "
           "sampler with keepTrees on before reading from it", caller);
}

// A sampler with no ResidualScaleControl, NOT one whose sigma is held: a
// gaussian sampler with family = gaussian(sigma = fixed(value)) pins sigma too,
// and driving it per sweep is the supported outer-Gibbs conditioning idiom.
bool sigmaIsPinned(const bartcore::SamplerBase& sampler) {
  return sampler.capabilities().residualScale == nullptr;
}

void refusePinnedSigmaChange(const bartcore::SamplerBase& sampler,
                             const char* caller) {
  if (!sigmaIsPinned(sampler)) return;
  if (sampler.capabilities().varianceForest != nullptr)
    refuse(DBARTS_UNSUPPORTED,
           "%s: this sampler's variance forest owns the residual scale; "
           "there is no single sigma to set", caller);
  // the only other way to have no scale to set, so no second test
  refuse(DBARTS_UNSUPPORTED,
         "%s: this response family fixes the residual standard deviation "
         "by definition; only gaussian and aft samplers carry a sigma to "
         "set", caller);
}

// The scan is the engine's own (bartcore/chain.hpp), restated here so a surface
// can refuse before the install rather than after it.
void refuseNonBinaryMask(const double* active, size_t numObservations) {
  if (active == NULL) return;
  for (size_t i = 0; i < numObservations; ++i)
    if (active[i] != 0.0 && active[i] != 1.0)
      refuse(DBARTS_INVALID_ARGUMENT,
             "active rows must be exactly 0 or 1: a fractional value is a "
             "weighted likelihood, which the latent families have no "
             "coherent form for");
}

void validateColumnValues(const bartcore::ColumnStore& store, size_t column,
                          bartcore::DenseColumnValues values,
                          size_t numValues) {
  if (!store.isFactor(column)) return;
  // the store's own transaction refuses either kind's off-table value; this
  // fires first so the message names the kind rather than the cut grid
  const char* message =
    store.splitsBySubset(column)
      ? "categorical predictor values must be existing category codes"
      : "ordered factor predictor values must be existing level codes";
  for (size_t i = 0; i < numValues; ++i) {
    if (!store.categoricalValueIsValid(column, values.at(i)))
      refuse(DBARTS_INVALID_ARGUMENT, "%s", message);
  }
}

void refuseLevelCountPastCeiling(bartcore::ColumnKind kind, double count) {
  std::uint32_t ceiling = bartcore::maxLevelsForKind(kind);
  if (count <= static_cast<double>(ceiling)) return;
  if (kind == bartcore::ColumnKind::categorical)
    refuse(DBARTS_INVALID_ARGUMENT,
           "a categorical predictor supports at most %u levels",
           static_cast<unsigned int>(ceiling));
  refuse(DBARTS_INVALID_ARGUMENT,
         "an ordered factor predictor supports at most %u levels",
         static_cast<unsigned int>(ceiling));
}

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
    if (source < numSparseColumns &&
        referenceMeta[source] != undeclaredReference)
      refuse(DBARTS_INVALID_ARGUMENT,
             "a sparse predictor column may declare a reference level only "
             "for a categorical predictor");
  }
}

namespace {

/// Errors on a structSize below the first release's of \p type.
void refuseSmallStruct(const SizedStruct& type, size_t givenSize,
                       const char* caller) {
  if (givenSize < type.firstSize)
    refuse(DBARTS_INVALID_ARGUMENT, "%s: structSize %lu is smaller than any %s",
           caller, static_cast<unsigned long>(givenSize), type.type);
}

} // namespace

size_t readStructSize(const SizedStruct& type, const void* given,
                      const char* name, const char* caller) {
  if (given == nullptr)
    refuse(DBARTS_INVALID_ARGUMENT, "%s: %s is NULL", caller, name);
  size_t givenSize;
  std::memcpy(&givenSize, given, sizeof givenSize);
  // a size nobody set: reading every field as absent instead would make
  // nothing, without a word, of a struct the caller filled
  if (givenSize == 0) {
    const std::string orEntry = type.hasInitEntry
      ? std::string(", or ") + type.type + "_init(&s, sizeof s)" : "";
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: %s.structSize is 0 - set it to sizeof(%s) (e.g. %s s = %s%s)",
           caller, name, type.type, type.type, type.initializer,
           orEntry.c_str());
  }
  refuseSmallStruct(type, givenSize, caller);
  return givenSize;
}

size_t readKnownFields(void* known, const SizedStruct& type, const void* given,
                       const char* name, const char* caller) {
  const size_t givenSize = readStructSize(type, given, name, caller);
  std::memset(known, 0, type.knownSize);
  std::memcpy(known, given, std::min(givenSize, type.knownSize));
  std::memcpy(known, &type.knownSize, sizeof type.knownSize);
  return givenSize;
}

void readSizedStruct(void* known, const SizedStruct& type, const void* given,
                     const char* name, const char* caller) {
  const size_t givenSize = readKnownFields(known, type, given, name, caller);
  const unsigned char* bytes = static_cast<const unsigned char*>(given);
  for (size_t i = type.knownSize; i < givenSize; ++i)
    if (bytes[i] != 0)
      refuse(DBARTS_UNSUPPORTED,
             "%s: %s is larger than this build knows and byte %lu past its end "
             "is not zero", caller, name,
             static_cast<unsigned long>(i - type.knownSize));
}

void initializeSizedStruct(void* given, size_t givenSize,
                           const SizedStruct& type, const void* initial,
                           const char* name, const char* caller) {
  if (given == nullptr)
    refuse(DBARTS_INVALID_ARGUMENT, "%s: %s is NULL", caller, name);
  refuseSmallStruct(type, givenSize, caller);
  std::memset(given, 0, givenSize);
  std::memcpy(given, initial, std::min(givenSize, type.knownSize));
  std::memcpy(given, &givenSize, sizeof givenSize);
}

PredictorDescription describeSource(const dbarts_predictor_source* given,
                                    const char* caller) {
  if (given == NULL)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: the predictor source cannot be NULL", caller);
  dbarts_predictor_source source;
  readSizedStruct(&source, sourceStruct, given, "source", caller);

  PredictorDescription description;
  description.numRows = source.numRows;
  description.numColumns = source.numColumns;
  description.denseValues = source.denseValues;
  description.numDenseColumns = source.numColumns;
  description.denseCodes = source.denseCodes;
  description.numDenseCodeColumns = source.numDenseCodeColumns;
  description.denseChannels = source.denseChannels;
  description.numCscColumns = source.numCscColumns;
  description.cscColumnPointers = source.cscColumnPointers;
  description.cscRowIndices = source.cscRowIndices;
  description.cscValues = source.cscValues;
  description.columnSources = source.columnSources;
  description.columnTypes = source.columnTypes;
  description.categoryCounts = source.categoryCounts;
  description.referenceCodes = source.referenceCodes;
  return description;
}

// Every refusal here exists because the source declares its own shape: an
// argument that does not describe itself is refused rather than read to the
// sampler's width.
bartcore::PredictorSource
translateSource(const PredictorDescription& source,
                const bartcore::ColumnKind* storeTypes, size_t numColumns,
                const char* caller,
                std::vector<bartcore::xint_t>& referenceCodes) {
  if (source.numColumns != numColumns)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: the source declares %lu columns; %lu are required", caller,
           static_cast<unsigned long>(source.numColumns),
           static_cast<unsigned long>(numColumns));

  // per block, whether any column reads it: a block a column needs must be
  // present, which is what is refused below the sweep
  bool anyDoubleDense = false, anyCodedDense = false, anyCsc = false;
  for (size_t j = 0; j < numColumns; ++j) {
    unsigned long column = static_cast<unsigned long>(j);
    if (source.columnTypes != NULL &&
        source.columnTypes[j] != DBARTS_COLUMN_ORDINAL &&
        source.columnTypes[j] != DBARTS_COLUMN_CATEGORICAL &&
        source.columnTypes[j] != DBARTS_COLUMN_ORDERED_FACTOR)
      refuse(DBARTS_INVALID_ARGUMENT,
             "%s: source.columnTypes[%lu] is not one of "
             "DBARTS_COLUMN_ORDINAL, DBARTS_COLUMN_CATEGORICAL, "
             "DBARTS_COLUMN_ORDERED_FACTOR", caller, column);
    if (source.categoryCounts != NULL &&
        source.categoryCounts[j] > bartcore::maxCategories)
      refuse(DBARTS_INVALID_ARGUMENT,
             "%s: source.categoryCounts[%lu] exceeds the %lu category limit",
             caller, column,
             static_cast<unsigned long>(bartcore::maxCategories));
    if (source.referenceCodes != NULL &&
        static_cast<std::int64_t>(source.referenceCodes[j]) >
          static_cast<std::int64_t>(bartcore::maxCategories))
      refuse(DBARTS_INVALID_ARGUMENT,
             "%s: source.referenceCodes[%lu] exceeds the %lu category limit",
             caller, column,
             static_cast<unsigned long>(bartcore::maxCategories));
    std::int32_t which = source.columnSources != NULL
      ? source.columnSources[j] : static_cast<std::int32_t>(j);
    if (which < 0) {
      if (static_cast<size_t>(~which) >= source.numCscColumns)
        refuse(DBARTS_INVALID_ARGUMENT,
               "%s: source.columnSources[%lu] names CSC column %lu, but the "
               "source declares %lu", caller, column,
               static_cast<unsigned long>(~which),
               static_cast<unsigned long>(source.numCscColumns));
      anyCsc = true;
      continue;
    }
    const char* map =
      source.denseChannels != NULL ? "denseChannels" : "columnSources";
    std::int32_t channel =
      source.denseChannels != NULL ? source.denseChannels[j] : which;
    if (channel < 0) {
      if (static_cast<size_t>(~channel) >= source.numDenseCodeColumns)
        refuse(DBARTS_INVALID_ARGUMENT,
               "%s: source.%s[%lu] names code column %lu, but the source "
               "declares %lu", caller, map, column,
               static_cast<unsigned long>(~channel),
               static_cast<unsigned long>(source.numDenseCodeColumns));
      anyCodedDense = true;
    } else {
      if (static_cast<size_t>(channel) >= source.numDenseColumns)
        refuse(DBARTS_INVALID_ARGUMENT,
               "%s: source.%s[%lu] names dense column %lu, past the source's "
               "own width", caller, map, column,
               static_cast<unsigned long>(channel));
      anyDoubleDense = true;
    }
  }
  // a block is required by the columns that read it, not by the other one
  // being present
  if (anyDoubleDense && source.denseValues == NULL)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: a dense-backed column names no denseValues", caller);
  if (anyCodedDense && source.denseCodes == NULL)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: a code-backed column names no denseCodes", caller);
  if (anyCsc && (source.cscColumnPointers == NULL ||
                 source.cscRowIndices == NULL || source.cscValues == NULL))
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: a CSC-backed column names an incomplete CSC triple", caller);

  // the shared rule reads a reference per CSC column, so one declared for any
  // column a CSC column backs counts against every other it backs
  if (anyCsc && source.referenceCodes != NULL) {
    std::vector<int> declared(source.numCscColumns, undeclaredReference);
    for (size_t j = 0; j < numColumns; ++j)
      if (source.columnSources[j] < 0 && source.referenceCodes[j] >= 0)
        declared[static_cast<size_t>(~source.columnSources[j])] =
          source.referenceCodes[j];
    refuseCscReferenceAgainstStore(storeTypes, source.columnSources,
                                   numColumns, declared.data(),
                                   source.numCscColumns);
  }

  bartcore::PredictorSource view;
  view.numRows = source.numRows;
  view.numColumns = numColumns;
  view.denseValues = source.denseValues;
  view.denseCodes = source.denseCodes;
  view.denseChannels = source.denseChannels;
  // handed on only when a column reads it, so a caller that leaves stray CSC
  // pointers beside an all-dense map keeps the dense fast path
  if (anyCsc) {
    view.cscColumnPointers = source.cscColumnPointers;
    view.cscRowIndices = source.cscRowIndices;
    view.cscValues = source.cscValues;
  }
  view.columnSources = source.columnSources;
  view.categoryCounts = source.categoryCounts;
  if (source.referenceCodes != NULL) {
    referenceCodes.resize(numColumns);
    for (size_t j = 0; j < numColumns; ++j)
      referenceCodes[j] = static_cast<bartcore::xint_t>(
        std::max(source.referenceCodes[j], std::int32_t{0}));
    view.referenceCodes = referenceCodes.data();
  }
  return view;
}

void refuseBadLevelIndices(const double* y, size_t numLevels,
                           size_t numObservations, const char* caller,
                           const char* advice) {
  for (size_t i = 0; i < numObservations; ++i)
    if (!std::isfinite(y[i]) || y[i] != std::floor(y[i]) || y[i] < 0.0 ||
        y[i] >= static_cast<double>(numLevels))
      refuse(DBARTS_INVALID_ARGUMENT,
             "%s: an ordinal response must be an integer category index in "
             "[0, %lu]%s", caller, static_cast<unsigned long>(numLevels - 1),
             advice);
}

void refuseSparseLeafCovariate(const bartcore::SamplerShape& shape,
                               const bartcore::PredictorSource& source) {
  for (size_t k = 0; k < shape.numLeafCovariates; ++k)
    if (source.sourceOf(shape.leafCovariateColumns[k]) < 0)
      refuse(DBARTS_INVALID_ARGUMENT,
             "a leaf covariate column cannot be a sparse test column; "
             "supply it as a dense test column");
}

void validateTestContainerAgainstStore(
    const bartcore::ColumnStore& store,
    const bartcore::PredictorSource& view) {
  for (size_t j = 0; j < store.numPredictors; ++j) {
    if (!store.isFactor(j)) continue;
    const char* testMessage = store.splitsBySubset(j)
      ? categoricalTestMessage : orderedFactorTestMessage;
    double bound = static_cast<double>(store.categoryCounts[j]);
    if (view.sourceOf(j) >= 0) {
      refuseInvalidCategoryCodes(view.denseColumn(j), view.numRows, bound,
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

void refuseTestMissingness(
    const bartcore::PredictorSource& source,
    const bartcore::ColumnKind* columnTypes,
    const std::function<bool(size_t)>& trainingHadMissing,
    const char* caller) {
  bartcore::PredictorSourceColumns columns(source, columnTypes);
  for (size_t j = 0; j < source.numColumns; ++j) {
    bartcore::PredictorSourceColumnReader column = columns.column(j);
    bool anyMissing = false;
    for (size_t i = 0; !anyMissing && i < source.numRows; ++i)
      anyMissing = bartcore::isNA(column.at(i));
    if (anyMissing && !trainingHadMissing(j))
      refuse(DBARTS_INVALID_ARGUMENT,
             "%s: test column %lu (counted from 0) has missing values but "
             "the training column had none, so no rule routes them", caller,
             static_cast<unsigned long>(j));
  }
}

void refuseInvalidSurvivalStatus(const double* status, size_t n) {
  for (size_t i = 0; i < n; ++i)
    if (status[i] != 0.0 && status[i] != 1.0)
      refuse(DBARTS_INVALID_ARGUMENT,
             "survival status must be 0 (censored) or 1 (event)");
}

bool dropsUnitWeights(bartcore::ResponseKind kind) {
  switch (kind) {
  case bartcore::ResponseKind::probit:
  case bartcore::ResponseKind::ordinal:
  case bartcore::ResponseKind::nbinom:
  case bartcore::ResponseKind::multinomial:
    return true;
  case bartcore::ResponseKind::gaussian:
  case bartcore::ResponseKind::studentT:
  case bartcore::ResponseKind::logistic:
  case bartcore::ResponseKind::aft:
    return false;
  }
  return false; // unreached: the switch above is total
}

bool allOnes(const double* weights, size_t n) {
  for (size_t i = 0; i < n; ++i)
    if (weights[i] != 1.0) return false;
  return true;
}

void refuseMultinomialWeightsOverCap(const double* weights,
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

void enforceMultinomialWeightPolicy(const double* weights, size_t n,
                                    const int* trials, const char* caller) {
  if (weights == NULL) return;
  for (size_t i = 0; i < n; ++i)
    if (!(weights[i] >= 0.0) || !std::isfinite(weights[i]) ||
        weights[i] != std::floor(weights[i]))
      refuse(DBARTS_INVALID_ARGUMENT,
             "multinomial weights are observation counts and must be "
             "non-negative whole numbers");
  refuseMultinomialWeightsOverCap(weights, n, trials, caller);
}

const char* const monotoneProposalMixMessage =
  "a monotone sampler proposes only birth and death moves: 'proposal.probs' "
  "must give swap, change, perturb and rule_gibbs zero probability";

bool proposalMixIsRefused(bartcore::LeafModelKind kind,
                          const bartcore::MoveSettings& settings) {
  return kind == bartcore::LeafModelKind::monotone &&
         (settings.swapProbability != 0.0 ||
          settings.changeProbability != 0.0 ||
          settings.perturbProbability != 0.0 ||
          settings.ruleGibbsProbability != 0.0);
}

} // namespace bartcore_bridge
