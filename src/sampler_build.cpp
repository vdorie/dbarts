#include "sampler_build.hpp"

#include <algorithm> // min
#include <cmath>     // fabs, floor, isfinite, sqrt
#include <cstddef>   // size_t
#include <cstring>   // memcpy, memset
#include <limits>    // quiet_NaN
#include <numbers>   // pi
#include <string>

#include <external/random.h>

using std::size_t;

namespace bartcore_bridge {

namespace {

constexpr double notStated = std::numeric_limits<double>::quiet_NaN();

/// A field of the extension, where 0 states nothing, as the engine's specs
/// hold it, where a NaN does.
double stated(double value) { return value != 0.0 ? value : notStated; }

const char* const storageSingleUnsupportedMessage =
  "storage = \"single\" is currently supported only for gaussian models "
  "with constant leaves";

const char* const categoricalTrainingMessage =
  "categorical predictors must hold integer category codes in [0, 65535)";
const char* const orderedFactorTrainingMessage =
  "ordered factor predictors must hold integer level codes in [0, 65534)";

/// Calls \p visit on every value column \p j's storage holds, which of a sparse
/// column is its stored ones alone.
template <typename Visit>
void forEachStoredValue(const bartcore::PredictorSource& source, size_t j,
                        Visit&& visit) {
  if (source.sourceOf(j) < 0) {
    ParsedCscCodes stored = parsedCscCodes(
      source.cscColumnPointers, source.cscValues, source.sourceOf(j));
    for (size_t i = 0; i < stored.numValues; ++i) visit(stored.values[i]);
  } else {
    bartcore::DenseColumnValues column = source.denseColumn(j);
    for (size_t i = 0; i < source.numRows; ++i) visit(column.at(i));
  }
}

bool columnHasMissing(const bartcore::PredictorSource& source, size_t j) {
  bool any = false;
  forEachStoredValue(source, j,
                     [&](double value) { any |= bartcore::isNA(value); });
  return any;
}

/// The level count the store will give factor column \p j: the one its source
/// declares, but never below what its own codes reach.
double trainingLevelCount(const bartcore::PredictorSource& x, size_t j) {
  double count = static_cast<double>(x.categoryCountOf(j));
  forEachStoredValue(x, j, [&](double code) {
    if (!bartcore::isNA(code) && code + 1.0 > count) count = code + 1.0;
  });
  return count;
}

/// Errors on a level code of column \p j outside [0, \p bound), wherever the
/// column's storage holds it; \p readsReference asks the same of the code a
/// sparse column's absent rows take.
void refuseColumnCodes(const bartcore::PredictorSource& source, size_t j,
                       double bound, bool readsReference,
                       const char* message) {
  if (source.sourceOf(j) >= 0) {
    refuseInvalidCategoryCodes(source.denseColumn(j), source.numRows, bound,
                               message);
    return;
  }
  ParsedCscCodes stored = parsedCscCodes(
    source.cscColumnPointers, source.cscValues, source.sourceOf(j));
  refuseInvalidCategoryCodes(stored.values, stored.numValues, bound, message);
  if (!readsReference) return;
  double reference = static_cast<double>(source.referenceCodeOf(j));
  refuseInvalidCategoryCodes(&reference, 1, bound, message);
}

/// Bounds every level code the store is about to ingest, over both factor
/// kinds: the store casts a factor column's observed maximum to an unsigned
/// level count, so a value outside the code range must be refused before it
/// reaches that cast. A declared level table bounds a training column outright;
/// without one its own codes fix the count, so they need only fall under the
/// kind's ceiling. A test column is bounded by the count the store will hold: a
/// factor is one on both sides of the fit, so a test value that is not an
/// existing level is refused rather than quantized onto the nearest boundary.
/// An unbounded code would mis-bin, shift past a tree's category mask, or
/// over-read a pooled bitmap.
void validateCategoricalPredictors(const PredictorViews& views,
                                   const char* caller) {
  for (size_t j = 0; j < views.kinds.size(); ++j) {
    bartcore::ColumnKind kind = views.kinds[j];
    if (kind == bartcore::ColumnKind::numeric) continue;
    bool categorical = kind == bartcore::ColumnKind::categorical;
    double declared = static_cast<double>(views.x.categoryCountOf(j));
    refuseLevelCountPastCeiling(kind, declared);
    double bound = declared > 0.0
      ? declared : static_cast<double>(bartcore::maxLevelsForKind(kind));
    refuseColumnCodes(views.x, j, bound, /*readsReference=*/false,
                      categorical ? categoricalTrainingMessage
                                  : orderedFactorTrainingMessage);
    // the absent rows' code is in no value the store reads a count from
    if (categorical && views.x.sourceOf(j) < 0 &&
        !(static_cast<double>(views.x.referenceCodeOf(j)) < declared))
      refuse(DBARTS_INVALID_ARGUMENT,
             "%s: the compressed sparse categorical column %lu (counted from "
             "0) needs its categoryCounts and a referenceCodes below it",
             caller, static_cast<unsigned long>(j));
  }
  if (views.xTest.numRows == 0) return;
  for (size_t j = 0; j < views.kinds.size(); ++j) {
    bartcore::ColumnKind kind = views.kinds[j];
    if (kind == bartcore::ColumnKind::numeric) continue;
    refuseColumnCodes(views.xTest, j,
                      trainingLevelCount(views.x, j),
                      /*readsReference=*/true,
                      kind == bartcore::ColumnKind::categorical
                        ? categoricalTestMessage : orderedFactorTestMessage);
  }
}

/// Reads a spec's two predictor sets, the training one fixing every column's
/// kind, a test set's among them.
void readPredictorViews(PredictorViews& views, const dbarts_sampler_spec& spec,
                        const char* caller) {
  PredictorDescription x = describeSource(spec.x, caller);
  if (x.numRows == 0 || x.numColumns == 0)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: x must have at least one row and one column", caller);
  // a type outside the list is read as numeric for the moment translateSource
  // takes to refuse it
  views.kinds.assign(x.numColumns, bartcore::ColumnKind::numeric);
  bool anyFactor = false;
  for (size_t j = 0; x.columnTypes != nullptr && j < x.numColumns; ++j) {
    if (x.columnTypes[j] == DBARTS_COLUMN_CATEGORICAL)
      views.kinds[j] = bartcore::ColumnKind::categorical;
    else if (x.columnTypes[j] == DBARTS_COLUMN_ORDERED_FACTOR)
      views.kinds[j] = bartcore::ColumnKind::orderedFactor;
    anyFactor = anyFactor || views.kinds[j] != bartcore::ColumnKind::numeric;
  }
  views.x = translateSource(x, views.kinds.data(), views.kinds.size(), caller,
                            views.referenceCodes);
  if (anyFactor) views.x.columnTypes = views.kinds.data();

  views.xTest = bartcore::PredictorSource{};
  if (spec.xTest != nullptr) {
    std::string label = std::string(caller) + ": xTest";
    PredictorDescription xTest = describeSource(spec.xTest, label.c_str());
    if (xTest.numRows > 0)
      views.xTest = translateSource(xTest, views.kinds.data(),
                                    views.kinds.size(), label.c_str(),
                                    views.testReferenceCodes);
  }
  validateCategoricalPredictors(views, caller);
}

/// The most cuts of column \p j's grid, held to what a grid can carry.
std::uint32_t cutCountOf(const dbarts_sampler_spec& spec, size_t j) {
  return spec.maxNumCuts != nullptr ? spec.maxNumCuts[j] : spec.numCuts;
}

void refuseBadCutCounts(const dbarts_sampler_spec& spec, size_t numPredictors,
                        const char* caller) {
  for (size_t j = 0; j < numPredictors; ++j)
    if (cutCountOf(spec, j) < 1 ||
        cutCountOf(spec, j) > bartcore::maxNumCutsRepresentable)
      refuse(DBARTS_INVALID_ARGUMENT,
             "%s: predictor %lu (counted from 0) must have from 1 to %u cuts",
             caller, static_cast<unsigned long>(j),
             static_cast<unsigned int>(bartcore::maxNumCutsRepresentable));
}

bartcore::MoveSettings moveSettingsOf(const ForestMoves& moves) {
  bartcore::MoveSettings settings;
  settings.birthOrDeathProbability = moves.birthOrDeath;
  settings.swapProbability = moves.swap;
  settings.changeProbability = moves.change;
  settings.perturbProbability = moves.perturb;
  settings.ruleGibbsProbability = moves.ruleGibbs;
  settings.birthProbability = moves.birth;
  settings.perturbWidth = moves.perturbWidth;
  settings.levelGibbs =
    moves.levelGibbs == LEVEL_GIBBS_ALWAYS ? bartcore::LevelGibbsMode::on
    : moves.levelGibbs == LEVEL_GIBBS_NEVER
      ? bartcore::LevelGibbsMode::off : bartcore::LevelGibbsMode::automatic;
  return settings;
}

/// Writes a mixture onto any of the engine's specs that carries one.
template <typename Spec>
void fillMixture(Spec& spec, const bartcore::MoveSettings& moves) {
  spec.birthOrDeathProbability = moves.birthOrDeathProbability;
  spec.swapProbability = moves.swapProbability;
  spec.changeProbability = moves.changeProbability;
  spec.perturbProbability = moves.perturbProbability;
  spec.perturbWidth = moves.perturbWidth;
  spec.ruleGibbsProbability = moves.ruleGibbsProbability;
  spec.birthProbability = moves.birthProbability;
}

/// Writes a forest's interactions and blocks onto any of the engine's specs
/// that carries them, the blocks' trees summing to its \p numTrees.
template <typename Spec>
void fillInteractionsAndBlocks(Spec& spec,
                               const InteractionRecord& interactions,
                               const BlockRecord& blocks, size_t numTrees,
                               const char* caller) {
  spec.interactionMaxOrder = interactions.maxOrder;
  spec.interactionForbiddenPairs = interactions.forbiddenPairs;
  spec.interactionNumForbiddenPairs = interactions.numForbiddenPairs;
  if (blocks.numBlocks == 0) return;
  // trees past the blocks' sum would belong to no block, and a sum past them
  // would leave a block short
  size_t sum = 0;
  for (size_t g = 0; g < blocks.numBlocks; ++g) sum += blocks.treeCounts[g];
  if (sum != numTrees)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: block tree counts must sum to numTrees", caller);
  spec.numBlocks = blocks.numBlocks;
  spec.blockOfColumn = blocks.blockOfColumn;
  spec.blockTreeCounts = blocks.treeCounts;
}

/// Why a kind of response does not combine several forests, null for one that
/// does. Admission turns on the calibration map having a latent scale to state
/// its leaf scales against, and on the response's own parameter block being
/// shown to interleave with the amplitude block.
const char* refusedAmplitudeKindReason(bartcore::ResponseKind kind) {
  if (bartcore::responseFacts(kind).admittedByAmplitudeCoupling) return nullptr;
  switch (kind) {
  case bartcore::ResponseKind::aft:
    return "an AFT (survival) response: it draws sigma, which the coupling "
           "pins, and its censoring status reaches no K-forest creation path";
  case bartcore::ResponseKind::ordinal:
    return "an ordinal response: its threshold block is not shown to "
           "interleave with the amplitude block";
  case bartcore::ResponseKind::nbinom:
    return "a count (nbinom) response: its shape block is not shown to "
           "interleave with the amplitude block";
  case bartcore::ResponseKind::gaussian:
  case bartcore::ResponseKind::studentT:
  case bartcore::ResponseKind::probit:
  case bartcore::ResponseKind::logistic:
  case bartcore::ResponseKind::multinomial:
    break;
  }
  return "this response family";
}

/// The rules of a binomial response's trials, which the response's own
/// successes are then held to.
void refuseBadTrials(const double* trials, size_t numObservations,
                     const char* caller) {
  for (size_t i = 0; i < numObservations; ++i)
    if (!(trials[i] >= 0.0) || !std::isfinite(trials[i]) ||
        trials[i] != std::floor(trials[i]))
      refuse(DBARTS_INVALID_ARGUMENT,
             "%s: trials must be non-negative whole numbers", caller);
  refuseTrialsOverCap(caller, trials, numObservations);
}

/// The node scale of a kind of response where none is stated, mirroring
/// defaultLeafScale() in R/model.R. A multinomial's comes from its own
/// calibration map, so its logistic one here is read by nothing. Every
/// enumerator is listed and there is no default arm, so a kind added without
/// one fails the tests' build.
double defaultLeafScale(bartcore::ResponseKind kind) {
  switch (kind) {
  case bartcore::ResponseKind::probit:
  case bartcore::ResponseKind::ordinal:
  case bartcore::ResponseKind::nbinom:
    return 3.0;
  case bartcore::ResponseKind::logistic:
  case bartcore::ResponseKind::multinomial:
    return std::numbers::pi * std::sqrt(3.0);
  case bartcore::ResponseKind::gaussian:
  case bartcore::ResponseKind::studentT:
  case bartcore::ResponseKind::aft:
    break;
  }
  return 0.5;
}

} // namespace

size_t readStructSize(const void* given, size_t firstSize, const char* name,
                      const char* type, const char* initializer,
                      const char* caller) {
  if (given == nullptr)
    refuse(DBARTS_INVALID_ARGUMENT, "%s: %s is NULL", caller, name);
  size_t givenSize;
  std::memcpy(&givenSize, given, sizeof givenSize);
  if (givenSize == 0)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: %s.structSize is 0 - set it to sizeof(%s) (e.g. %s s = %s, or "
           "%s_init(&s, sizeof s))", caller, name, type, type, initializer,
           type);
  if (givenSize < firstSize)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: structSize %lu is smaller than any %s", caller,
           static_cast<unsigned long>(givenSize), type);
  return givenSize;
}

void readSizedStruct(void* known, size_t knownSize, size_t firstSize,
                     const void* given, const char* name, const char* type,
                     const char* initializer, const char* caller) {
  const size_t givenSize =
    readStructSize(given, firstSize, name, type, initializer, caller);
  const unsigned char* bytes = static_cast<const unsigned char*>(given);
  for (size_t i = knownSize; i < givenSize; ++i)
    if (bytes[i] != 0)
      refuse(DBARTS_UNSUPPORTED,
             "%s: %s is larger than this build knows and byte %lu past its end "
             "is not zero", caller, name,
             static_cast<unsigned long>(i - knownSize));
  std::memset(known, 0, knownSize);
  std::memcpy(known, given, std::min(givenSize, knownSize));
  std::memcpy(known, &knownSize, sizeof knownSize);
}

void initializeSizedStruct(void* given, size_t givenSize, const void* initial,
                           size_t knownSize, size_t firstSize,
                           const char* name, const char* type,
                           const char* caller) {
  if (given == nullptr)
    refuse(DBARTS_INVALID_ARGUMENT, "%s: %s is NULL", caller, name);
  if (givenSize < firstSize)
    refuse(DBARTS_INVALID_ARGUMENT, "%s: structSize %lu is smaller than any %s",
           caller, static_cast<unsigned long>(givenSize), type);
  std::memset(given, 0, givenSize);
  std::memcpy(given, initial, std::min(givenSize, knownSize));
  std::memcpy(given, &givenSize, sizeof givenSize);
}

void validateWeightedResponse(bartcore::ResponseKind kind,
                              size_t numCategories, const double* y,
                              const double* trials, const double* weights,
                              double shape, size_t numObservations,
                              const char* caller) {
  validateResponseSupport(kind, numCategories, y, numObservations, caller,
                          trials);
  refuseWeightedTrialsOverCap(caller, weights, trials, numObservations);
  if (!bartcore::responseFacts(kind).carriesShape) return;
  // a fixed shape r is a Polya-Gamma draw per unit per row per sweep, the
  // cost the counts carry; the grid a drawn one comes from stops at 50
  if (shape > bartcore::maximumCount)
    refuseCountOverCap(caller, "nbinom", "a fixed 'shape'",
                       "each unit of the shape is a Polya-Gamma draw per row "
                       "per sweep");
  refuseWeightedCountsOverCap(caller, weights, y, numObservations, shape,
                              !(shape > 0.0));
}

std::unique_ptr<bartcore::ColumnStore>
buildStore(const dbarts_sampler_spec& spec, const SpecExtension& extension,
           const std::vector<size_t>& gatherColumns, const char* caller) {
  PredictorViews views;
  readPredictorViews(views, spec, caller);
  refuseBadCutCounts(spec, views.kinds.size(), caller);
  auto store = std::make_unique<bartcore::ColumnStore>();
  // the layout choice is read at build, so it is set before it
  store->sparseDensityCutoff = spec.sparseDensityThreshold;
  // the build decides which of the declared columns it must own a copy of. The
  // codes and counts are bounded above, so its refusal is the backstop: a
  // discarded one would publish a store whose later columns carry no grid
  if (!store->build(views.x, spec.maxNumCuts, spec.numCuts,
                    spec.useQuantiles != 0,
                    gatherColumns.empty() ? nullptr : gatherColumns.data(),
                    gatherColumns.size(), extension.recreation.cutGrid))
    refuse(DBARTS_INVALID_ARGUMENT,
           "a predictor column holds a level code the store cannot represent");
  return store;
}

void SamplerBuild::prepare(const dbarts_sampler_spec* spec,
                           const SpecExtension& extension,
                           const char* caller) {
  caller_ = caller;
  extension_ = extension;
  readSizedStruct(&spec_, sizeof spec_, firstSpecSize, spec, "spec",
                  "dbarts_sampler_spec", "DBARTS_SAMPLER_SPEC_INIT", caller);
  readFamily();
  if (extension_.store == nullptr) {
    readPredictorViews(views_, spec_, caller_);
    numObservations_ = views_.x.numRows;
    numPredictors_ = views_.x.numColumns;
    numTestRows_ = views_.xTest.numRows;
    refuseBadCutCounts(spec_, numPredictors_, caller_);
    const std::uint8_t* missingSeen = extension_.recreation.missingSeen;
    if (numTestRows_ > 0)
      refuseTestMissingness(
        views_.xTest, views_.kinds.data(),
        [&](size_t j) {
          return (missingSeen != nullptr && missingSeen[j] != 0) ||
                 columnHasMissing(views_.x, j);
        }, caller_);
  } else {
    numObservations_ = extension_.store->numObservations;
    numPredictors_ = extension_.store->numPredictors;
    numTestRows_ = extension_.store->numTestObservations;
  }
  readWeights();
  readResponse();
  refuseBadPriors();
  refuseBadRun();
  fillMoves();
  fillOptions();
  refuseSinglePrecision();
  if (isMultinomial()) fillMultinomial();
  else if (hasSeveralForests()) fillForests();
  adoptData();
}

void SamplerBuild::readFamily() {
  using Family = bartcore::ResponseFamily;
  using Kind = bartcore::ResponseKind;
  auto fits = [this](Family family, Kind kind) {
    family_ = family;
    facts_ = &bartcore::responseFacts(kind);
  };
  switch (spec_.family) {
  case DBARTS_FAMILY_AUTO:
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: family 0 (AUTO) is not a family; state a dbarts_family from "
           "GAUSSIAN to STUDENT", caller_);
  case DBARTS_FAMILY_GAUSSIAN: return fits(Family::gaussian, Kind::gaussian);
  // a gaussian response with its own errors
  case DBARTS_FAMILY_STUDENT: return fits(Family::gaussian, Kind::studentT);
  case DBARTS_FAMILY_PROBIT: return fits(Family::probit, Kind::probit);
  case DBARTS_FAMILY_LOGISTIC: return fits(Family::logistic, Kind::logistic);
  case DBARTS_FAMILY_AFT: return fits(Family::aft, Kind::aft);
  case DBARTS_FAMILY_ORDINAL: return fits(Family::ordinal, Kind::ordinal);
  case DBARTS_FAMILY_NBINOM: return fits(Family::nbinom, Kind::nbinom);
  case DBARTS_FAMILY_MULTINOMIAL:
    if (extension_.multinomial.counts == nullptr)
      refuse(DBARTS_UNSUPPORTED,
             "%s: this build creates no multinomial sampler from C", caller_);
    return fits(Family::logistic, Kind::multinomial); // one a category
  }
  refuse(DBARTS_UNSUPPORTED, "%s: family %d is not one this build creates",
         caller_, spec_.family);
}

void SamplerBuild::readWeights() {
  weights_ = spec_.weights;
  if (weights_ == nullptr) return;
  if (isMultinomial()) {
    enforceMultinomialWeightPolicy(weights_, numObservations_,
                                   extension_.multinomial.trials, caller_);
  } else {
    if (spec_.weightsType != DBARTS_WEIGHTS_PRECISION &&
        spec_.weightsType != DBARTS_WEIGHTS_FREQUENCY)
      refuse(DBARTS_INVALID_ARGUMENT,
             "%s: weightsType %d is not a dbarts_weights_type", caller_,
             spec_.weightsType);
    if (!facts_->hasResidualScale &&
        spec_.weightsType == DBARTS_WEIGHTS_PRECISION)
      refuse(DBARTS_INVALID_ARGUMENT,
             "%s: weights.type = \"precision\" needs a residual scale, and "
             "family %d has none: its weights count identical observations or, "
             "at 0 and 1, mark rows in and out", caller_, spec_.family);
    enforceBinaryWeightPolicy(facts_->kind, weights_, numObservations_,
                              caller_);
  }
  if (dropsUnitWeights(facts_->kind) && allOnes(weights_, numObservations_))
    weights_ = nullptr;
}

void SamplerBuild::readResponse() {
  if (isMultinomial()) return; // its counts ride the extension, y unread
  if (spec_.y == nullptr)
    refuse(DBARTS_INVALID_ARGUMENT, "%s: the response is NULL", caller_);
  if (spec_.trials != nullptr) {
    if (!facts_->takesTrials)
      refuse(DBARTS_INVALID_ARGUMENT,
             "%s: trials is read under DBARTS_FAMILY_LOGISTIC only; family %d "
             "takes no trial counts", caller_, spec_.family);
    refuseBadTrials(spec_.trials, numObservations_, caller_);
  }
  if (facts_->support == bartcore::ResponseSupport::categoryIndex &&
      spec_.numCategories < 2)
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: an ordinal response needs numCategories of at least 2",
           caller_);
  if (levelsCountFromZero())
    refuseBadLevelIndices(spec_.y, spec_.numCategories, numObservations_,
                          caller_, "");
  else
    validateWeightedResponse(facts_->kind, spec_.numCategories, spec_.y,
                             spec_.trials, weights_, spec_.shape,
                             numObservations_, caller_);
  if (facts_->carriesCensoring) {
    // a weighted truncated-latent draw is not a coherent likelihood
    if (weights_ != nullptr)
      refuse(DBARTS_UNSUPPORTED,
             "aft (survival) models do not support case weights");
    // rows taken of a built store come without one, and all run as censored
    if (spec_.survivalStatus != nullptr)
      refuseInvalidSurvivalStatus(spec_.survivalStatus, numObservations_);
    else if (extension_.store == nullptr)
      refuse(DBARTS_INVALID_ARGUMENT,
             "aft (survival) models require a status vector");
  }
  // after the families' own rules, which refuse such a value in their words
  for (size_t i = 0; i < numObservations_; ++i)
    if (!std::isfinite(spec_.y[i]))
      refuse(DBARTS_INVALID_ARGUMENT, "%s: the response must be finite",
             caller_);
  refuseNonFinite(spec_.offset, numObservations_, caller_, "offset");
}

void SamplerBuild::require(bool holds, const char* message) const {
  if (!holds) refuse(DBARTS_INVALID_ARGUMENT, "%s: %s", caller_, message);
}

void SamplerBuild::refuseBadPriors() const {
  auto isPositiveFinite = [](double value) {
    return std::isfinite(value) && value > 0.0;
  };
  if (facts_->hasResidualScale) {
    require(isPositiveFinite(spec_.sigmaEstimate),
            "a gaussian, Student-t or aft sampler needs a finite positive "
            "sigmaEstimate");
    // a quantile can round to 0 and can be infinite, and is then the caller's
    require(spec_.sigmaIsFixed != 0 ||
              (isPositiveFinite(spec_.sigmaPriorDf) &&
               spec_.sigmaPriorScale >= 0.0),
            "sigmaPriorDf must be finite and positive, and sigmaPriorScale "
            "not negative");
  }
  if (facts_->carriesResidualDf)
    require(std::isfinite(spec_.residualDf) && spec_.residualDf >= 0.0,
            "residualDf must be positive to fix the degrees of freedom, or 0 "
            "to estimate them");
  require(spec_.k > 0.0, "k must be positive");
  require(isPositiveFinite(spec_.nodeScale),
          "nodeScale must be finite and positive");
  const LeafRecord& leaf = extension_.leaf;
  if (leaf.model < DBARTS_LEAF_CONSTANT || leaf.model > DBARTS_LEAF_GP)
    refuse(DBARTS_INVALID_ARGUMENT, "%s: %d is not a dbarts_leaf_model",
           caller_, leaf.model);
  // directions beside linear or gp leaves are the factory's to refuse
  if (leaf.model == DBARTS_LEAF_CONSTANT || leaf.model == DBARTS_LEAF_MONOTONE)
    require((leaf.monotoneDirections != nullptr) ==
              (leaf.model == DBARTS_LEAF_MONOTONE),
            "monotoneDirections are given with DBARTS_LEAF_MONOTONE, and only "
            "then");
  require(spec_.namedSd == 0.0 || isPositiveFinite(spec_.namedSd),
          "namedSd must be finite and positive, or 0 for none");
  require(spec_.kIsDrawn == 0 ||
            (isPositiveFinite(spec_.kPriorDf) && spec_.kPriorScale > 0.0),
          "a drawn k needs a finite positive kPriorDf and a positive "
          "kPriorScale");
  // several forests state each their own trees, and these are then not read
  if (!hasSeveralForests()) {
    require(spec_.numTrees >= 1, "numTrees must be at least 1");
    require(spec_.base > 0.0 && spec_.base < 1.0, "base must be in (0, 1)");
    require(spec_.power > 0.0, "power must be positive");
  }
  if (spec_.splitProbabilities != nullptr) {
    bool noneNegative = true;
    double total = 0.0;
    for (size_t j = 0; j < numPredictors_; ++j) {
      noneNegative = noneNegative && spec_.splitProbabilities[j] >= 0.0;
      total += spec_.splitProbabilities[j];
    }
    require(noneNegative && std::fabs(total - 1.0) < sumToOneTolerance,
            "splitProbabilities must not be negative and must sum to 1");
  }
  if (spec_.useDart != 0)
    require(isPositiveFinite(spec_.dartA) && isPositiveFinite(spec_.dartB) &&
              isPositiveFinite(spec_.dartAlpha) &&
              std::isfinite(spec_.dartRho),
            "dartA, dartB and dartAlpha must be finite and positive, and "
            "dartRho finite");
  // a forest of two or more trees gives each a prior chosen so that their
  // product has the residual prior's mean of sigma^2, which is finite only
  // above df 2
  if (extension_.variance.numTrees >= 2 && spec_.sigmaIsFixed == 0 &&
      !(spec_.sigmaPriorDf > 2.0))
    refuse(DBARTS_INVALID_ARGUMENT,
           "%s: a variance forest of %lu trees needs sigmaPriorDf above 2",
           caller_, static_cast<unsigned long>(extension_.variance.numTrees));
}

void SamplerBuild::refuseBadRun() const {
  require(spec_.numChains >= 1, "numChains must be at least 1");
  require(spec_.numThreads >= 1, "numThreads must be at least 1");
  require(spec_.numThin >= 1, "numThin must be at least 1");
  require(spec_.printEvery >= 1, "printEvery must be at least 1");
  require(spec_.hasSeed != 0 || spec_.chainSeeds != nullptr,
          "no seed: set spec.hasSeed and spec.seed, or spec.chainSeeds");
  // the cap is the exponent of an enumeration
  require(spec_.categoricalExhaustiveCap >= 2 &&
            spec_.categoricalExhaustiveCap <= 30,
          "categoricalExhaustiveCap must be from 2 to 30");
  require(spec_.sparseDensityThreshold >= 0.0 &&
            spec_.sparseDensityThreshold <= 1.0,
          "sparseDensityThreshold must be in [0, 1]");
}

void SamplerBuild::fillMoves() {
  if (extension_.moves != nullptr) moves_ = moveSettingsOf(*extension_.moves);
  const size_t numForests = isMultinomial() ? spec_.numCategories
    : hasSeveralForests() ? extension_.numForests : 1;
  auto settingsOr = [&](const ForestMoves* own) {
    return own != nullptr ? moveSettingsOf(*own) : moves_;
  };
  forestMoves_.clear();
  for (size_t f = 0; f < numForests; ++f)
    forestMoves_.push_back(settingsOr(hasSeveralForests()
                                        ? extension_.forests[f].moves
                                        : extension_.forestMoves));
  varianceMoves_ = settingsOr(extension_.variance.moves);
}

void SamplerBuild::fillOptions() {
  options_ = bartcore::SamplerOptions{};
  options_.numTrees = hasSeveralForests() ? extension_.forests[0].numTrees
                                          : spec_.numTrees;
  options_.base = hasSeveralForests() ? extension_.forests[0].base : spec_.base;
  options_.power =
    hasSeveralForests() ? extension_.forests[0].power : spec_.power;
  options_.numChains = spec_.numChains;
  options_.numThreads = spec_.numThreads;
  options_.numThin = spec_.numThin;
  options_.k = spec_.k;
  options_.nodeScale = spec_.nodeScale;
  options_.namedSd = stated(spec_.namedSd);
  options_.updateK = spec_.kIsDrawn != 0;
  options_.kHyperprior.degreesOfFreedom = spec_.kPriorDf;
  options_.kHyperprior.scale = spec_.kPriorScale;
  options_.splitProbabilities = spec_.splitProbabilities;
  options_.useDart = spec_.useDart != 0;
  options_.dart.betaA = spec_.dartA;
  options_.dart.betaB = spec_.dartB;
  options_.dart.rho = spec_.dartRho;
  options_.dart.alpha = spec_.dartAlpha;
  options_.dart.updateAlpha = spec_.dartUpdateAlpha != 0;
  options_.dart.updateDelay = spec_.dartUpdateDelay;
  options_.keepTrees = spec_.keepTrees != 0;
  options_.numSamplesToStore = spec_.numSamplesToStore;
  options_.verbose = spec_.verbose != 0;
  options_.printEvery = spec_.printEvery;
  options_.fp32Residual = spec_.singlePrecisionResidual != 0;
  options_.categoricalExhaustiveCap = spec_.categoricalExhaustiveCap;
  options_.testFitParallelCutoff = spec_.testFitParallelCutoff;
  options_.predictParallelCutoff = spec_.predictParallelCutoff;
  options_.sparseDensityThreshold = spec_.sparseDensityThreshold;

  options_.sigmaIsFixed = spec_.sigmaIsFixed != 0 && facts_->hasResidualScale;
  if (facts_->carriesResidualDf) options_.residualDf = spec_.residualDf;
  if (facts_->carriesOrdinalThresholds)
    options_.numCategories = spec_.numCategories;
  if (facts_->carriesShape) options_.shape = spec_.shape;
  if (facts_->carriesCensoring)
    options_.survivalStatus = spec_.survivalStatus; // copied by the response
  // a family with a residual scale reads its weights as stated; probit and
  // ordinal weights are 0 and 1, the rows in, which the engine reads as its
  // mask; the rest are counts, whatever is stated beside no weights
  if (facts_->weights == bartcore::WeightsMeaning::counts ||
      (facts_->hasResidualScale &&
       spec_.weightsType == DBARTS_WEIGHTS_FREQUENCY))
    options_.weightsReading = bartcore::WeightsReading::frequency;

  options_.maxNumCuts = spec_.numCuts;
  options_.maxNumCutsPerVariable = spec_.maxNumCuts;
  options_.useQuantiles = spec_.useQuantiles != 0;
  options_.predictors = views_.x;

  fillMixture(options_, moves_);
  options_.levelGibbs = moves_.levelGibbs;
  options_.rescaleTrees = extension_.skipsRescale == 0;
  options_.freshLatentsAfterChange = extension_.skipsFreshLatents == 0;

  const LeafRecord& leaf = extension_.leaf;
  if (leaf.model == DBARTS_LEAF_LINEAR || leaf.model == DBARTS_LEAF_GP) {
    options_.leafCovariateColumns = leaf.covariates;
    options_.numLeafCovariates = leaf.numCovariates;
  }
  options_.gpLeaves = leaf.model == DBARTS_LEAF_GP;
  options_.gpLengthscales = leaf.lengthscales;
  if (leaf.maxLeafSize != 0) options_.gpMaxLeafSize = leaf.maxLeafSize;
  options_.monotoneDirections = leaf.monotoneDirections;
  options_.monotonePrior = leaf.monotoneIsJoint != 0 ? 1 : 0;

  options_.forestColumns = extension_.columns;
  options_.numForestColumns = extension_.numColumns;
  fillInteractionsAndBlocks(options_, extension_.interactions,
                            extension_.blocks, options_.numTrees, caller_);

  const VarianceRecord& variance = extension_.variance;
  if (variance.numTrees > 0) {
    options_.numVarianceTrees = variance.numTrees;
    options_.varianceBase = variance.base;
    options_.variancePower = variance.power;
    options_.varianceForestColumns = variance.columns;
    options_.numVarianceForestColumns = variance.numColumns;
  }

  options_.missingSeen = extension_.recreation.missingSeen;
  options_.suppliedCutGrid = extension_.recreation.cutGrid;
  options_.suppliedStandardization = extension_.recreation.standardization;
  if (!hasSeveralForests()) options_.activeRows = extension_.activeRows;
  options_.tooFewUnitsIn = extension_.tooFewUnitsIn != 0;
}

// The single-precision residual is built for the gaussian constant leaf alone,
// and the factory would otherwise drop the request without a word. Several
// forests refuse it among the rest of what they do not read.
void SamplerBuild::refuseSinglePrecision() const {
  if (!options_.fp32Residual) return;
  if (extension_.store != nullptr)
    refuse(DBARTS_UNSUPPORTED,
           "storage = \"single\" is not supported for this sampler");
  if (!facts_->admitsSinglePrecision ||
      options_.numLeafCovariates != 0 || options_.gpLeaves ||
      bartcore::monotoneConstraintIsActive(options_, numPredictors_))
    refuse(DBARTS_UNSUPPORTED, "%s", storageSingleUnsupportedMessage);
  if (options_.numVarianceTrees > 0)
    refuse(DBARTS_UNSUPPORTED,
           "storage = \"single\" is not supported with a heteroscedastic "
           "variance forest");
}

// Every option the several-forest constructor does not read, refused rather
// than dropped in silence. The calibration map fixes every forest's leaf scale
// and k, a forest is built with no DART and no split probabilities, the
// constant leaf is the one instantiation, the variance forest is built only
// beside one forest, the cut cap is one number and the test surface is left
// undefined. The leaf prior reaches the forests with no basis that state no sd
// (bartcore::forestsTakeLeafPrior), so k, its prior and a named sd are then
// read.
void SamplerBuild::refuseForestComposition() const {
  // Student-t errors are named among the offenders below, so the reason is the
  // one of the response without them
  if (const char* reason = refusedAmplitudeKindReason(
        bartcore::responseKindFor(family_, notStated)))
    refuse(DBARTS_UNSUPPORTED,
           "a model of several forests does not support %s", reason);
  if (!views_.x.isDenseColumnar())
    refuse(DBARTS_UNSUPPORTED,
           "a model of several forests requires dense predictors");
  bool shared = bartcore::forestsTakeLeafPrior(amplitude_.forests);
  const char* offender = nullptr;
  if (options_.useDart) offender = "a DART tree prior";
  else if (options_.splitProbabilities != nullptr)
    offender = "split probabilities";
  else if (options_.monotoneDirections != nullptr)
    offender = "monotone constraints";
  else if (options_.numLeafCovariates != 0 || options_.gpLeaves)
    offender = "a linear or Gaussian-process leaf prior";
  else if (options_.updateK && !shared) offender = "a k hyperprior";
  else if (options_.k != 2.0 && !shared) offender = "a non-default k";
  else if (options_.nodeScale != defaultLeafScale(facts_->kind))
    offender = "a non-default leaf scale";
  // the check above does not fire on a model that names its sd instead, which
  // the calibration map would drop in silence
  else if (std::isfinite(options_.namedSd) && !shared)
    offender = "a named leaf-prior sd";
  else if (std::isfinite(options_.residualDf)) offender = "Student-t residuals";
  else if (options_.numVarianceTrees > 0) offender = "a variance forest";
  else if (options_.fp32Residual) offender = "single-precision storage";
  else if (numTestRows_ > 0) offender = "test predictors";
  for (size_t j = 1; offender == nullptr && j < numPredictors_; ++j)
    if (cutCountOf(spec_, j) != cutCountOf(spec_, 0))
      offender = "per-column cut counts";
  if (offender != nullptr)
    refuse(DBARTS_UNSUPPORTED,
           "a model of several forests does not support %s; drop it or fit a "
           "single-forest model", offender);
}

void SamplerBuild::fillForests() {
  const RecreationRecord& recreation = extension_.recreation;
  amplitude_ = bartcore::AmplitudeSpec{};
  amplitude_.family = family_;
  amplitude_.anchor = stated(recreation.forestAnchor);
  amplitude_.unit = stated(recreation.forestUnit);
  amplitude_.activeRows = extension_.activeRows;
  amplitude_.forests.resize(extension_.numForests);
  bases_.resize(extension_.numForests);
  for (size_t f = 0; f < extension_.numForests; ++f) {
    const ForestRecord& record = extension_.forests[f];
    bartcore::ForestSpec& forest = amplitude_.forests[f];
    forest.forest.numTrees = record.numTrees;
    forest.forest.base = record.base;
    forest.forest.power = record.power;
    forest.forest.columns = record.columns;
    forest.forest.numColumns = record.numColumns;
    // each forest is built from its own spec and never reads the options'
    // mixture; one stating its own takes it once the sampler stands
    fillMixture(forest.forest, moves_);
    fillInteractionsAndBlocks(forest.forest, record.interactions,
                              record.blocks, record.numTrees, caller_);
    forest.sd = stated(record.sd);
    forest.sdMultiple = stated(record.sdMultiple);
    forest.updateAmplitude = record.updateAmplitude != 0;
    forest.amplitudeDf = stated(record.amplitudeDf);
    if (recreation.forestShares != nullptr)
      forest.share = stated(recreation.forestShares[f]);
    if (record.basis == nullptr) continue;
    forest.kind = record.kind == FOREST_KIND_NUMERIC
      ? bartcore::ForestKind::numeric : bartcore::ForestKind::levels;
    if (recreation.basisScales != nullptr)
      forest.basisScale = stated(recreation.basisScales[f]);
  }
  // ahead of the bases, whose checks mean nothing to a model that is refused
  refuseForestComposition();
  for (size_t f = 0; f < extension_.numForests; ++f) {
    const ForestRecord& record = extension_.forests[f];
    if (record.basis == nullptr) continue;
    size_t q = record.numBasisColumns;
    bases_[f].resize(numObservations_ * q);
    for (size_t i = 0; i < numObservations_; ++i)
      for (size_t j = 0; j < q; ++j) {
        double value = record.basis[j * numObservations_ + i];
        if (!std::isfinite(value))
          refuse(DBARTS_INVALID_ARGUMENT,
                 "a forest basis value is not finite");
        bases_[f][i * q + j] = value;
      }
    amplitude_.forests[f].basis = bases_[f].data(); // copied by the chains
    amplitude_.forests[f].numBasisColumns = q;
  }
}

void SamplerBuild::fillMultinomial() {
  if (!views_.x.isDenseColumnar())
    refuse(DBARTS_UNSUPPORTED, "multinomial requires dense predictors");
  if (numTestRows_ > 0 && !views_.xTest.isDenseColumnar())
    refuse(DBARTS_UNSUPPORTED,
           "multinomial (softmax) models require a dense test matrix");
  if (spec_.numCategories < 2)
    refuse(DBARTS_INVALID_ARGUMENT,
           "multinomial requires at least two categories");
  // the category forests take their leaf scale from the softmax calibration
  // map, so a named sd has nowhere to land; nodeScale is not read at all, as
  // it holds a family's default that no one stated
  if (std::isfinite(options_.namedSd))
    refuse(DBARTS_UNSUPPORTED,
           "a multinomial forest does not support a named leaf-prior sd; "
           "its leaf scale comes from the softmax calibration map");
  multinomial_ = bartcore::MultinomialSpec{};
  multinomial_.numCategories = spec_.numCategories;
  multinomial_.counts = extension_.multinomial.counts;
  multinomial_.trials = extension_.multinomial.trials;
  multinomial_.offset = extension_.multinomial.categoryOffset;
  multinomial_.k = options_.k;
  multinomial_.forest.numTrees = options_.numTrees;
  multinomial_.forest.base = options_.base;
  multinomial_.forest.power = options_.power;
  multinomial_.forest.columns = extension_.columns;
  multinomial_.forest.numColumns = extension_.numColumns;
  fillMixture(multinomial_.forest, moves_);
  fillInteractionsAndBlocks(multinomial_.forest, extension_.interactions,
                            extension_.blocks, options_.numTrees, caller_);
}

// The engine borrows these for the sampler's lifetime, so it borrows buffers
// the holder owns, and every one is sized to the sampler's own counts whether
// the spec fills it or not, which leaves a later set a copy into storage that
// already exists.
void SamplerBuild::adoptData() {
  holder_.reset(new dbarts_sampler_t{nullptr, ChainRngs{}, true});
  holder_->ownedWeights.resize(numObservations_);
  weights_ = adoptVector(holder_->ownedWeights, weights_, numObservations_);
  multinomial_.weights = weights_;
  if (isMultinomial()) return;
  holder_->ownedResponse.resize(numObservations_);
  holder_->ownedOffset.resize(numObservations_);
  holder_->ownedTestOffset.resize(numTestRows_);
  spec_.y = adoptVector(holder_->ownedResponse, spec_.y, numObservations_);
  if (levelsCountFromZero())
    for (double& level : holder_->ownedResponse) level += 1.0;
  spec_.offset =
    adoptVector(holder_->ownedOffset, spec_.offset, numObservations_);
  spec_.testOffset =
    adoptVector(holder_->ownedTestOffset, spec_.testOffset, numTestRows_);
  options_.trials = adoptVector(holder_->ownedBinomialTrials, spec_.trials,
                                numObservations_);
  // one empty per-forest weight slot per forest keeps the engine's
  // pass-through until a caller installs one
  if (hasSeveralForests())
    holder_->ownedForestWeights.resize(extension_.numForests);
}

// Every chain gets its own Mersenne twister, so worker threads never touch R
// and results do not depend on the thread count. One seed goes to a generator
// that hands each chain its own, so a single-chain run under it reproduces the
// first chain of any run of several.
void SamplerBuild::makeGenerators() {
  auto makeTwister = [](std::uint_least32_t seed) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    if (rng != nullptr && ext_rng_setSeed(rng, seed) != 0) {
      ext_rng_destroy(rng);
      rng = nullptr;
    }
    if (rng == nullptr)
      refuse(DBARTS_OUT_OF_MEMORY, "could not allocate rng");
    return rng;
  };
  ChainRngs seeder(1);
  if (spec_.chainSeeds == nullptr) seeder[0] = makeTwister(spec_.seed);
  holder_->rngs = ChainRngs(spec_.numChains);
  for (size_t c = 0; c < spec_.numChains; ++c)
    holder_->rngs[c] = makeTwister(
      spec_.chainSeeds != nullptr
        ? spec_.chainSeeds[c]
        : static_cast<std::uint_least32_t>(
            ext_rng_simulateUnsignedIntegerUniformInRange(
              seeder[0], 0, static_cast<std::uint_least32_t>(-1))));
}

// Null from a factory is a composition it cannot build, which the R surface
// refuses first.
std::unique_ptr<bartcore::SamplerBase> SamplerBuild::createEngine() {
  const double* x = views_.x.denseValues;
  ext_rng* const* rngs = holder_->rngs.data();
  std::unique_ptr<bartcore::SamplerBase> sampler;
  const char* message;
  if (isMultinomial()) {
    message = "a multinomial (softmax) model does not support a "
              "heteroscedastic variance forest or a monotone constraint";
    sampler = bartcore::createMultinomialSampler(
      x, numObservations_, numPredictors_, options_, multinomial_, rngs);
  } else if (hasSeveralForests()) {
    message = "invalid forest specification";
    sampler = bartcore::createAmplitudeSampler(
      x, spec_.y, numObservations_, numPredictors_, weights_, spec_.offset,
      spec_.sigmaEstimate, spec_.sigmaPriorDf, spec_.sigmaPriorScale, options_,
      amplitude_, rngs);
  } else if (extension_.store != nullptr) {
    message = "invalid fold specification: either a leaf covariate column "
              "is not among those the data handle was told to gather raw "
              "values for at creation, or the fold's sampler cannot take the "
              "composition: a monotone constraint, trials outside the "
              "logistic family, or a variance forest combined with a family "
              "other than gaussian or aft, Student-t residuals, or leaf "
              "covariates";
    sampler = bartcore::createSamplerOverStore(
      std::move(*extension_.store), spec_.y, weights_, spec_.offset, family_,
      spec_.sigmaEstimate, spec_.sigmaPriorDf, spec_.sigmaPriorScale, options_,
      rngs);
  } else {
    message = "invalid sampler specification: the leaf covariate "
              "designation is not one the leaf models can take, a "
              "monotone direction sits on a categorical predictor or "
              "beside leaf covariates, or a "
              "variance forest is combined with a family other than "
              "gaussian or aft, Student-t residuals, leaf covariates, or "
              "a monotone constraint";
    sampler = bartcore::createSampler(
      x, spec_.y, numObservations_, numPredictors_, weights_, spec_.offset,
      family_, spec_.sigmaEstimate, spec_.sigmaPriorDf, spec_.sigmaPriorScale,
      options_, rngs);
  }
  if (sampler == nullptr) refuse(DBARTS_UNSUPPORTED, "%s", message);
  return sampler;
}

// Every forest was built with the sampler-wide settings; one that states its
// own takes them here, before any run, which is creating with them.
void SamplerBuild::installMoves() {
  bartcore::SamplerBase& sampler = *holder_->sampler;
  bartcore::LeafModelKind leafModel = sampler.shape().leafModel;
  bool refused = proposalMixIsRefused(leafModel, moves_);
  for (const bartcore::MoveSettings& settings : forestMoves_)
    refused = refused || proposalMixIsRefused(leafModel, settings);
  if (refused)
    refuse(DBARTS_INVALID_ARGUMENT, "%s", monotoneProposalMixMessage);

  bool anyStated =
    extension_.forestMoves != nullptr || extension_.variance.moves != nullptr;
  for (size_t f = 0; f < extension_.numForests; ++f)
    anyStated = anyStated || extension_.forests[f].moves != nullptr;
  if (anyStated)
    sampler.setMoveSettings(
      forestMoves_,
      sampler.capabilities().varianceForest != nullptr ? &varianceMoves_
                                                       : nullptr);
}

void SamplerBuild::installTestSet() {
  if (numTestRows_ == 0) return;
  bartcore::SamplerBase& sampler = *holder_->sampler;
  if (extension_.store == nullptr) {
    refuseSparseLeafCovariate(sampler.shape(), views_.xTest);
    if (!sampler.setTestData(views_.xTest))
      refuse(DBARTS_INVALID_ARGUMENT,
             "a predictor column holds a level code the store cannot "
             "represent");
  }
  if (!isMultinomial())
    sampler.setTestOffset(spec_.testOffset);
  else if (extension_.multinomial.categoryTestOffset != nullptr)
    sampler.capabilities().countsCoupling->setCategoryTestOffset(
      extension_.multinomial.categoryTestOffset);
}

std::unique_ptr<dbarts_sampler_t> SamplerBuild::finish() {
  makeGenerators();
  holder_->sampler = createEngine();
  installMoves();
  installTestSet();
  return std::move(holder_);
}

std::unique_ptr<dbarts_sampler_t>
buildSampler(const dbarts_sampler_spec* spec, const SpecExtension& extension,
             const char* caller) {
  SamplerBuild build;
  build.prepare(spec, extension, caller);
  return build.finish();
}

} // namespace bartcore_bridge
