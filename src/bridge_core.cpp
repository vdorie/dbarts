#include "bridge_core.hpp"

#include <algorithm> // max
#include <cstring>   // memcpy

using std::size_t;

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
  refuse(DBARTS_UNSUPPORTED,
         "%s: a multi-forest sampler (%lu forests) has no tested warm "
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
// The flat C API reuses this guard's SCALE arm on its own setResponse and
// setOffset entries, and answers the conduit arm - a fixed property of the
// sampler, so no argument would have worked - through the predicate below
// rather than by unwinding.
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
  bool rowsOnCounts = scaleHalfOnly && shape.supportsCountsMutation;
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

// A saved gp draw is a set of kernel weights: it has no mean term a new
// response shift could be carried into and no record of the center, scale or
// lengthscale it replays under, so the conversions every other leaf model's
// saved draws get have nothing to act on.
bool holdsSavedGPDraws(const bartcore::SamplerShape& shape) {
  return shape.usesFunctionLeaves && shape.numSavedDraws > 0;
}

// The re-anchor of a response that has a scale: gaussian (Student-t and the
// heteroscedastic variants included), aft and nbinom, whose transform or count
// center updateScale re-derives. A probit, logistic or ordinal response is
// scale-free, so updateScale derives nothing for it and moves no saved draw.
// A switch over every enumerator with no default arm, so a family added later
// is classified here or tests/cpp's -Werror=switch stops it (the package build,
// where CRAN forbids making a warning an error, only warns); an unclassified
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
  if (updateScale == 0) return;
  bartcore::SamplerShape shape = sampler.shape();
  if (!holdsSavedGPDraws(shape) || !familyHasResponseScale(shape.family))
    return;
  refuse(DBARTS_INVALID_ARGUMENT,
         "%s: 'updateScale' cannot be TRUE for a sampler with gp leaves "
         "that holds saved draws: re-derive the scale during burn-in, "
         "before draws are saved (burn-in sweeps, or keepTrees off until "
         "the scale is fixed), or make a new sampler", caller);
}

// No one response transform fits chains on their own offsets, so the refusal
// is the whole answer; a family with no response scale has none to re-derive
// and takes the request.
void refuseChainOffsetRederivation(const bartcore::SamplerBase& sampler,
                                   const char* caller, int updateScale) {
  if (updateScale == 0 ||
      !familyHasResponseScale(sampler.shape().family) ||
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
  refuse(DBARTS_UNSUPPORTED,
         "%s: its response is the n x 2 count pair of successes and "
         "failures, which this entry, taking one vector, does not read; "
         "pass the pair, or the successes against the trials held, to the "
         "R sampler's $setResponse, or make a new sampler", caller);
}

// The weight policy, stated once for creation and every mutation conduit: a
// probit or ordinal weight is membership, 0 or 1, the one thing those
// families can read off a weight, since a weighted truncated-normal latent
// likelihood has no tractable form; logistic treats weights as observation
// counts (its PG(w, psi) latent is the sum of w PG(1, psi) draws), so they
// must be finite non-negative whole numbers, a 0 a row out - an infinite
// count never finishes its draw; gaussian takes any finite
// non-negative weight. The R layer mirrors this, so these errors backstop
// direct-API consumers, and the mutation entries reuse it rather than stating
// a second text.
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
        refuse(DBARTS_INVALID_ARGUMENT,
               "probit models do not support weights other than 0 and 1, "
               "which mark rows in and out of the likelihood: a weighted "
               "probit has no tractable latent-variable form, and weighted "
               "binary regression is family = \"logistic\"");
  if (family == bartcore::ResponseFamily::ordinal)
    for (size_t i = 0; i < numObservations; ++i)
      if (weights[i] != 0.0 && weights[i] != 1.0)
        refuse(DBARTS_INVALID_ARGUMENT,
               "ordinal models do not support weights other than 0 and 1, "
               "which mark rows in and out of the likelihood: a weighted "
               "truncated-normal latent likelihood is not a coherent "
               "model");
  // logistic weights are counts, a 0 a row out of the likelihood
  if (family == bartcore::ResponseFamily::logistic)
    for (size_t i = 0; i < numObservations; ++i) {
      if (!(weights[i] >= 0.0) || !std::isfinite(weights[i]) ||
          weights[i] != std::floor(weights[i]))
        refuse(DBARTS_INVALID_ARGUMENT,
               "logistic weights are observation counts and must be "
               "non-negative whole numbers");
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
        refuse(DBARTS_INVALID_ARGUMENT,
               "nbinom weights are observation counts and must be "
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
        refuse(DBARTS_INVALID_ARGUMENT,
               "gaussian case weights must be finite and non-negative: a "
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
  refuse(DBARTS_UNSUPPORTED,
         "aft (survival) models do not support case weights, so no "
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
// The creation prologue and the flat C API both call this, so creation and
// every mutation conduit state one rule.
void validateResponseSupport(bartcore::ResponseFamily family,
                             size_t numCategories, const double* y,
                             size_t numObservations, const char* caller,
                             const double* trials) {
  if (y == NULL) return;
  if (family == bartcore::ResponseFamily::logistic && trials != NULL) {
    for (size_t i = 0; i < numObservations; ++i)
      if (!(y[i] >= 0.0 && y[i] <= trials[i]) || y[i] != std::floor(y[i]))
        refuse(DBARTS_INVALID_ARGUMENT,
               "%s: a binomial response's successes must be whole numbers "
               "from 0 to the row's trials", caller);
    return;
  }
  switch (family) {
  case bartcore::ResponseFamily::probit:
  case bartcore::ResponseFamily::logistic:
    for (size_t i = 0; i < numObservations; ++i)
      if (y[i] != 0.0 && y[i] != 1.0)
        refuse(DBARTS_INVALID_ARGUMENT,
               "%s: a binary (probit/logistic) response must be coded 0 or "
               "1; fit family = \"gaussian\" for a continuous response",
               caller);
    break;
  case bartcore::ResponseFamily::ordinal:
    for (size_t i = 0; i < numObservations; ++i)
      if (!std::isfinite(y[i]) || y[i] != std::floor(y[i]) || y[i] < 1.0 ||
          y[i] > static_cast<double>(numCategories))
        refuse(DBARTS_INVALID_ARGUMENT,
               "%s: an ordinal response must be an integer category index "
               "in [1, %lu], the coding fixed when the sampler was created; "
               "make a new sampler to change the category set", caller,
               static_cast<unsigned long>(numCategories));
    break;
  case bartcore::ResponseFamily::nbinom:
    for (size_t i = 0; i < numObservations; ++i) {
      if (!std::isfinite(y[i]) || y[i] < 0.0 || y[i] != std::floor(y[i]))
        refuse(DBARTS_INVALID_ARGUMENT,
               "%s: family \"nbinom\" requires a non-negative integer "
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
      refuse(DBARTS_INVALID_ARGUMENT,
             "%s: %s contains non-finite values", caller, what);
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
// undefined are refused. The flat C API answers the same condition on its own
// predict entry, through the predicate below.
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
// The flat C API answers the same condition on dbarts_sampler_setSigma, through
// the predicate below.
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
    refuse(DBARTS_UNSUPPORTED,
           "%s: this sampler's variance forest owns the residual scale; "
           "there is no single sigma to set", caller);
  // the only other disjunct, so no second test
  refuse(DBARTS_UNSUPPORTED,
         "%s: this response family fixes the residual standard deviation "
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
      refuse(DBARTS_INVALID_ARGUMENT,
             "active rows must be exactly 0 or 1: a fractional value is a "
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
      refuse(DBARTS_INVALID_ARGUMENT, "%s", message);
  }
}

// A sparse column's declared reference level is the code its IMPLICIT rows
// take, which only a categorical column has: whatever the container declares,
// the engine reads an ordinal column's implicit rows as the quantized zero, so
// a reference against one is malformed rather than an alternative implicit
// value - and the container's own densification would read that column
// differently from the engine.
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

// Every refusal here exists because the source declares its own shape: an
// argument that does not describe itself is refused rather than read to the
// sampler's width.
bartcore::PredictorSource
translateSource(const PredictorDescription& source,
                const bartcore::ColumnKind* storeTypes, size_t numColumns,
                size_t numRowsRequired, const char* caller,
                std::vector<bartcore::xint_t>& referenceCodes) {
  if (source.numColumns != numColumns)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: the source declares %lu columns; %lu are required", caller,
           static_cast<unsigned long>(source.numColumns),
           static_cast<unsigned long>(numColumns));
  if (numRowsRequired != 0 && source.numRows != numRowsRequired)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: the source declares %lu rows; %lu are required", caller,
           static_cast<unsigned long>(source.numRows),
           static_cast<unsigned long>(numRowsRequired));

  // per channel, whether any column reads it: a channel a column needs must be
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
    std::int32_t channel =
      source.denseChannels != NULL ? source.denseChannels[j] : which;
    if (channel < 0) {
      if (static_cast<size_t>(~channel) >= source.numDenseCodeColumns)
        refuse(DBARTS_INVALID_ARGUMENT,
               "%s: source.columnSources[%lu] names code column %lu, but "
               "the source declares %lu", caller, column,
               static_cast<unsigned long>(~channel),
               static_cast<unsigned long>(source.numDenseCodeColumns));
      anyCodedDense = true;
    } else {
      if (static_cast<size_t>(channel) >= source.numDenseColumns)
        refuse(DBARTS_INVALID_ARGUMENT,
               "%s: source.columnSources[%lu] names dense column %lu, past "
               "the source's own width", caller, column,
               static_cast<unsigned long>(channel));
      anyDoubleDense = true;
    }
  }
  // a channel is required by the columns that read it, not by the other one
  // being present: a code channel beside a numeric dense column does not
  // supply that column's values
  if (anyDoubleDense && source.denseValues == NULL)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: a dense-backed column names no denseValues", caller);
  if (anyCodedDense && source.denseCodes == NULL)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: a factor column names no denseCodes", caller);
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
  view.cscColumnPointers = source.cscColumnPointers;
  view.cscRowIndices = source.cscRowIndices;
  view.cscValues = source.cscValues;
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

// A designated leaf covariate reads contiguous raw values, which CSC storage
// does not serve. The test-store entrances answer this with setTestData's false
// return; a read-only replay builds no store, so it checks the view itself and
// raises the same text.
void refuseSparseLeafCovariate(const bartcore::SamplerShape& shape,
                               const bartcore::PredictorSource& source) {
  for (size_t k = 0; k < shape.numLeafCovariates; ++k)
    if (source.sourceOf(shape.leafCovariateColumns[k]) < 0)
      refuse(DBARTS_INVALID_ARGUMENT,
             "a leaf covariate column cannot be a sparse test column; "
             "supply it as a dense test column");
}

// Bound a parsed test view's factor codes, over BOTH kinds, against the
// STORE's fixed level counts - the training-side bound the view's author
// cannot see, since its own declared K is the caller's, not the sampler's.
// Covers a dense-backed column's slice, a CSC-backed column's stored codes, and
// the reference code its implicit rows read. The container mutation entrances
// run this after parseTestContainer and before any store change: creation-time
// validation is long past there, and setTestData would otherwise quantize an
// unbounded code straight into the test store.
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

} // namespace bartcore_bridge
