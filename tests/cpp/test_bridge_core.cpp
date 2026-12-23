// The R-free half of the bridge: each shared refusal throws a Refusal carrying
// its status and its whole text, and lets through what it should, and the one
// translate stage reads a described predictor set in the blocks it names. The
// text is compared whole because a guard passes it on as it stands, on every
// surface.

#include "common.hpp"

#include <cstring>
#include <stdexcept>
#include <string>

#include "bridge_core.hpp"

using bartcore_bridge::Refusal;
using bartcore_bridge::ResponseConduit;

namespace {

/// What a call refused with: DBARTS_OK and no text where it returned. Any other
/// exception passes through, failing the binary.
struct Outcome {
  int status = DBARTS_OK;
  std::string text;
};

template <typename Call> Outcome outcomeOf(Call&& call) {
  try {
    call();
  } catch (const Refusal& refusal) {
    return { refusal.status(), refusal.what() };
  }
  return {};
}

template <typename Call>
void checkRefused(Call&& call, int status, const std::string& text,
                  const char* what) {
  Outcome outcome = outcomeOf(call);
  bool matches = outcome.status == status && outcome.text == text;
  if (!matches)
    printf("  status %d, text '%s'\n", outcome.status, outcome.text.c_str());
  check(matches, what);
}

template <typename Call> void checkAccepted(Call&& call, const char* what) {
  checkRefused(call, DBARTS_OK, "", what);
}

constexpr double nan = std::numeric_limits<double>::quiet_NaN();
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr std::size_t n = 40, p = 2;

/// Small samplers, one per shape the refusals tell apart.
struct Samplers {
  std::vector<double> x, y, binary, counts;
  std::vector<int> categoryCounts, trials;
  bartcore_bridge::ChainRngs rngs{1};

  Samplers()
      : x(n * p), y(n), binary(n), counts(n), categoryCounts(2 * n, 0),
        trials(n, 1) {
    rngs[0] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[0], 1913u);
    for (double& value : x)
      value = ext_rng_simulateContinuousUniform(rngs[0]);
    for (std::size_t i = 0; i < n; ++i) {
      y[i] = x[i] - x[i + n];
      binary[i] = i % 2 == 0 ? 0.0 : 1.0;
      counts[i] = static_cast<double>(i % 5);
      categoryCounts[i + (i % 2) * n] = 1;
    }
  }

  std::unique_ptr<SamplerBase> single(ResponseFamily family,
                                      SamplerOptions options = {}) {
    options.numTrees = 4;
    const std::vector<double>& response =
      family == ResponseFamily::gaussian || family == ResponseFamily::aft
        ? y : family == ResponseFamily::nbinom ? counts : binary;
    return createSampler(x.data(), response.data(), n, p, nullptr, nullptr,
                         family, 1.0, 3.0, 0.378, options, rngs.data());
  }

  std::unique_ptr<SamplerBase> amplitude() {
    AmplitudeSpec spec;
    spec.mu.numTrees = 4;
    spec.tau.numTrees = 4;
    spec.z = binary.data();
    return createAmplitudeSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                                  1.0, 3.0, 0.378, SamplerOptions(), spec,
                                  rngs.data());
  }

  std::unique_ptr<SamplerBase> multinomial() {
    MultinomialSpec spec;
    spec.numCategories = 2;
    spec.counts = categoryCounts.data();
    spec.trials = trials.data();
    spec.forest.numTrees = 4;
    return createMultinomialSampler(x.data(), n, p, SamplerOptions(), spec,
                                    rngs.data());
  }
};

// The exception itself: its text is the format's whole expansion, and a caller
// that catches only the standard types still has it.
void testRefuse() {
  checkRefused(
    [] {
      bartcore_bridge::refuse(DBARTS_UNSUPPORTED, "%s: %lu of %.0f", "entry",
                              3ul, 1e6);
    },
    DBARTS_UNSUPPORTED, "entry: 3 of 1000000",
    "bridge refuse: the status and the formatted text");
  const std::string percent = "100%s of it";
  checkRefused(
    [&] {
      bartcore_bridge::refuse(DBARTS_INVALID_ARGUMENT, "%s", percent.c_str());
    },
    DBARTS_INVALID_ARGUMENT, percent,
    "bridge refuse: an argument is not read as a format");
  bool standard = false;
  try {
    bartcore_bridge::refuse(DBARTS_INVALID_ARGUMENT, "text");
  } catch (const std::invalid_argument& error) {
    standard = std::strcmp(error.what(), "text") == 0;
  }
  check(standard, "bridge refuse: the exception is a std::invalid_argument");
}

// The refusals that turn on what kind of sampler it is.
void testSamplerRefusals(Samplers& samplers) {
  auto gaussian = samplers.single(ResponseFamily::gaussian);
  auto probit = samplers.single(ResponseFamily::probit);
  auto aft = samplers.single(ResponseFamily::aft);
  auto amplitude = samplers.amplitude();
  auto multinomial = samplers.multinomial();
  SamplerOptions varianceOptions;
  varianceOptions.numVarianceTrees = 3;
  auto variance = samplers.single(ResponseFamily::gaussian, varianceOptions);
  check(gaussian && probit && aft && amplitude && multinomial && variance,
        "bridge refusals: the fixture's samplers build");

  auto mutation = [](const SamplerBase& sampler) {
    return [&] { bartcore_bridge::refuseMultiForestMutation(sampler, "e"); };
  };
  checkAccepted(mutation(*gaussian), "bridge: one forest takes a mutation");
  checkRefused(mutation(*amplitude), DBARTS_UNSUPPORTED,
               "e: a multi-forest sampler fixes its data at creation; make a "
               "new sampler instead",
               "bridge: several forests refuse a whole-model mutation");

  auto warmStart = [](const SamplerBase& sampler) {
    return [&] { bartcore_bridge::refuseMultiForestWarmStart(sampler, "e"); };
  };
  checkAccepted(warmStart(*gaussian), "bridge: one forest takes a warm start");
  checkRefused(warmStart(*amplitude), DBARTS_UNSUPPORTED,
               "e: a multi-forest sampler (2 forests) has no tested warm "
               "start from a donor; draw from the prior or grow from the root "
               "instead",
               "bridge: several forests refuse a donor warm start");

  auto conduit = [](const SamplerBase& sampler, ResponseConduit which,
                    int updateScale) {
    return [&sampler, which, updateScale] {
      bartcore_bridge::refuseMultiForestResponseMutation(sampler, "e", which,
                                                         updateScale);
    };
  };
  checkAccepted(conduit(*gaussian, ResponseConduit::response, 1),
                "bridge: one forest takes a response and its scale");
  checkAccepted(conduit(*amplitude, ResponseConduit::response, 0),
                "bridge: a coupling that opts in takes a response at the "
                "pinned transform");
  checkRefused(conduit(*amplitude, ResponseConduit::offset, 1),
               DBARTS_INVALID_ARGUMENT,
               "e: a multi-forest sampler supports an offset swap only with "
               "updateScale = FALSE, which pins the response transform its "
               "per-forest leaf calibrations are stated against",
               "bridge: a re-derived scale is an argument's fault");
  checkRefused(conduit(*multinomial, ResponseConduit::response, 0),
               DBARTS_UNSUPPORTED,
               "e: this sampler's response is its n x K count matrix; replace "
               "it through the counts channel",
               "bridge: a softmax names its counts channel");
  checkRefused(conduit(*multinomial, ResponseConduit::offset, 0),
               DBARTS_UNSUPPORTED,
               "e: this sampler's offset is its n x K category matrix, "
               "which a flat offset cannot express; write it through the "
               "category offset channel",
               "bridge: a softmax names its category offset channel");
  checkAccepted(conduit(*multinomial, ResponseConduit::activeRows, 1),
                "bridge: a softmax's mask has no scale to move");

  auto testFits = [](const SamplerBase& sampler) {
    return [&] { bartcore_bridge::refuseUndefinedTestFits(sampler, "e"); };
  };
  checkAccepted(testFits(*gaussian), "bridge: one forest has test fits");
  checkAccepted(testFits(*multinomial), "bridge: a softmax has test fits");
  checkRefused(testFits(*amplitude), DBARTS_UNSUPPORTED,
               "e: a sampler of several forests has no combined fit at rows "
               "other than its own; replay the forests separately with "
               "$predictForests and recombine them instead",
               "bridge: amplitudes have no test fits");

  auto sigma = [](const SamplerBase& sampler) {
    return [&] { bartcore_bridge::refusePinnedSigmaChange(sampler, "e"); };
  };
  checkAccepted(sigma(*gaussian), "bridge: a gaussian sampler has a sigma");
  checkAccepted(sigma(*aft), "bridge: an aft sampler has a sigma");
  checkRefused(sigma(*probit), DBARTS_UNSUPPORTED,
               "e: this response family fixes the residual standard deviation "
               "by definition; only gaussian and aft samplers carry a sigma "
               "to set",
               "bridge: probit fixes its sigma");
  checkRefused(sigma(*variance), DBARTS_UNSUPPORTED,
               "e: this sampler's variance forest owns the residual scale; "
               "there is no single sigma to set",
               "bridge: a variance forest owns the residual scale");

  checkAccepted([&] { bartcore_bridge::refuseBinaryWeightChange(*gaussian); },
                "bridge: a gaussian sampler takes new weights");
  checkRefused([&] { bartcore_bridge::refuseBinaryWeightChange(*aft); },
               DBARTS_UNSUPPORTED,
               "aft (survival) models do not support case weights, so no "
               "weighted likelihood can be set after creation",
               "bridge: aft takes no weights");

  bartcore::SamplerShape shape = gaussian->shape();
  checkAccepted([&] { bartcore_bridge::refuseBinomialResponseSwap(shape, "e"); },
                "bridge: a response with no trials swaps");
  shape.holdsTrials = true;
  checkRefused([&] { bartcore_bridge::refuseBinomialResponseSwap(shape, "e"); },
               DBARTS_UNSUPPORTED,
               "e: its response is the n x 2 count pair of successes and "
               "failures, which this entry, taking one vector, does not read; "
               "pass the pair, or the successes against the trials held, to "
               "the R sampler's $setResponse, or make a new sampler",
               "bridge: a binomial response refuses one vector");

  bartcore_bridge::refuseSavedGPDrawReanchor(*gaussian, "e", 1);
  bartcore_bridge::refuseChainOffsetRederivation(*gaussian, "e", 1);
  bartcore_bridge::refuseEmptyTreeStore(*gaussian, "e");
  SamplerOptions keeping;
  keeping.keepTrees = true;
  keeping.numSamplesToStore = 2;
  auto unrun = samplers.single(ResponseFamily::gaussian, keeping);
  checkRefused([&] { bartcore_bridge::refuseEmptyTreeStore(*unrun, "e"); },
               DBARTS_INVALID_ARGUMENT,
               "e: the saved-tree store holds no recorded draws; run the "
               "sampler with keepTrees on before reading from it",
               "bridge: a store with nothing recorded is not read");
}

// The refusals that read values.
void testValueRefusals(Samplers& samplers) {
  const double finite[3] = { 0.0, 1.0, 2.0 };
  const double missing[3] = { 0.0, 1.0, nan };
  auto nonFinite = [](const double* values) {
    return [values] {
      bartcore_bridge::refuseNonFinite(values, 3, "e", "offset");
    };
  };
  checkAccepted(nonFinite(finite), "bridge: finite values pass");
  checkAccepted(nonFinite(nullptr), "bridge: no values pass");
  checkRefused(nonFinite(missing), DBARTS_INVALID_ARGUMENT,
               "e: offset contains non-finite values",
               "bridge: a NaN in the last row is found");

  auto support = [](ResponseFamily family, std::vector<double> y) {
    return [family, y] {
      bartcore_bridge::validateResponseSupport(family, 3, y.data(), y.size(),
                                               "e");
    };
  };
  checkAccepted(support(ResponseFamily::probit, { 0.0, 1.0 }),
                "bridge: 0/1 is a binary response");
  checkRefused(support(ResponseFamily::logistic, { 0.0, 2.0 }),
               DBARTS_INVALID_ARGUMENT,
               "e: a binary (probit/logistic) response must be coded 0 or 1; "
               "fit family = \"gaussian\" for a continuous response",
               "bridge: a binary response is 0/1");
  checkAccepted(support(ResponseFamily::ordinal, { 1.0, 3.0 }),
                "bridge: an ordinal response in range passes");
  checkRefused(support(ResponseFamily::ordinal, { 1.0, 4.0 }),
               DBARTS_INVALID_ARGUMENT,
               "e: an ordinal response must be an integer category index in "
               "[1, 3], the coding fixed when the sampler was created; make a "
               "new sampler to change the category set",
               "bridge: an ordinal response is a category index");
  checkRefused(support(ResponseFamily::nbinom, { 1.0, -1.0 }),
               DBARTS_INVALID_ARGUMENT,
               "e: family \"nbinom\" requires a non-negative integer (count) "
               "response",
               "bridge: an nbinom response is a count");
  const std::string overCap =
    "e: family \"nbinom\" requires counts no larger than 1000000; the shape "
    "grid's count histogram is sized from the largest count, so a larger one "
    "allocates without bound";
  checkAccepted(support(ResponseFamily::nbinom, { bartcore::maximumCount }),
                "bridge: a count at the cap passes");
  checkRefused(support(ResponseFamily::nbinom, { bartcore::maximumCount + 1 }),
               DBARTS_INVALID_ARGUMENT, overCap,
               "bridge: a count past the cap is refused");

  // the swap conduits' whole rule, finiteness ahead of the support
  auto nbinom = samplers.single(ResponseFamily::nbinom);
  std::vector<double> swapped = samplers.counts;
  auto swap = [&] {
    bartcore_bridge::refuseSwappedResponse(*nbinom, swapped.data(), "e");
  };
  checkAccepted(swap, "bridge: a response of counts swaps");
  swapped[n - 1] = bartcore::maximumCount + 1;
  checkRefused(swap, DBARTS_INVALID_ARGUMENT, overCap,
               "bridge: a swapped count past the cap is refused");
  swapped[0] = inf;
  checkRefused(swap, DBARTS_INVALID_ARGUMENT,
               "e: response contains non-finite values",
               "bridge: finiteness is read before the support");

  const double weights[2] = { 1.0, 2.0 };
  const double trials[2] = { 1.0, bartcore::maximumCount };
  checkRefused(
    [&] { bartcore_bridge::refuseWeightedTrialsOverCap("e", weights, trials, 2); },
    DBARTS_INVALID_ARGUMENT,
    "e: family \"logistic\" requires 'weights' times the trials no larger "
    "than 1000000; each unit of a count is a Polya-Gamma draw per sweep",
    "bridge: weighted trials meet the cap");
  checkRefused(
    [&] {
      bartcore_bridge::refuseWeightedCountsOverCap("e", weights, trials, 2,
                                                   1.0, false);
    },
    DBARTS_INVALID_ARGUMENT,
    "e: family \"nbinom\" requires 'weights' times (y + r) no larger than "
    "1000000; each unit of a count is a Polya-Gamma draw per sweep",
    "bridge: weighted counts meet the cap");

  auto policy = [](ResponseFamily family, double weight) {
    return [family, weight] {
      bartcore_bridge::enforceBinaryWeightPolicy(family, &weight, 1, "e");
    };
  };
  checkAccepted(policy(ResponseFamily::gaussian, 0.5),
                "bridge: a gaussian weight is a precision");
  checkRefused(policy(ResponseFamily::gaussian, -0.5), DBARTS_INVALID_ARGUMENT,
               "gaussian case weights must be finite and non-negative: a "
               "weight is a precision multiplier, sd_i = sigma / sqrt(w_i)",
               "bridge: a negative gaussian weight is refused");
  checkAccepted(policy(ResponseFamily::probit, 0.0),
                "bridge: a probit weight of 0 is a row out");
  checkRefused(policy(ResponseFamily::probit, 0.5), DBARTS_INVALID_ARGUMENT,
               "probit models do not support weights other than 0 and 1, "
               "which mark rows in and out of the likelihood: a weighted "
               "probit has no tractable latent-variable form, and weighted "
               "binary regression is family = \"logistic\"",
               "bridge: a probit weight is 0 or 1");
  checkRefused(policy(ResponseFamily::ordinal, 2.0), DBARTS_INVALID_ARGUMENT,
               "ordinal models do not support weights other than 0 and 1, "
               "which mark rows in and out of the likelihood: a weighted "
               "truncated-normal latent likelihood is not a coherent model",
               "bridge: an ordinal weight is 0 or 1");
  checkAccepted(policy(ResponseFamily::logistic, 0.5),
                "bridge: a logistic count need not be whole");
  for (double weight : { -1.0, inf, nan })
    checkRefused(policy(ResponseFamily::logistic, weight),
                 DBARTS_INVALID_ARGUMENT,
                 "logistic weights are observation counts and must be finite "
                 "and non-negative",
                 "bridge: a logistic weight is a count");
  checkRefused(policy(ResponseFamily::logistic, bartcore::maximumCount + 1),
               DBARTS_INVALID_ARGUMENT,
               "e: family \"logistic\" requires 'weights' no larger than "
               "1000000; each unit of a count is a Polya-Gamma draw per sweep",
               "bridge: a logistic weight meets the cap");
  checkRefused(policy(ResponseFamily::nbinom, 0.5), DBARTS_INVALID_ARGUMENT,
               "nbinom weights are observation counts and must be "
               "non-negative whole numbers; an exposure belongs in the offset "
               "as a log-exposure term",
               "bridge: an nbinom weight is a count");

  const double mask[2] = { 1.0, 0.5 };
  checkAccepted([&] { bartcore_bridge::refuseNonBinaryMask(mask, 1); },
                "bridge: a 0/1 mask passes");
  checkRefused([&] { bartcore_bridge::refuseNonBinaryMask(mask, 2); },
               DBARTS_INVALID_ARGUMENT,
               "active rows must be exactly 0 or 1: a fractional value is a "
               "weighted likelihood, which the latent families have no "
               "coherent form for",
               "bridge: a fractional mask is refused");
}

/// A three-row source of four columns, one per way a column is stored: doubles,
/// codes, and two CSC columns, the last a categorical one whose absent rows
/// take level 2.
struct MixedSource {
  const double values[6] = { 0.5, 1.5, 2.5, -1.0, -2.0, -3.0 };
  const std::int32_t codes[6] = { 9, 9, 9, 1, bartcore::naDenseCode, 0 };
  const std::int32_t channels[4] = { 1, ~1, 0, 0 };
  const std::int32_t sources[4] = { 1, 1, ~0, ~1 };
  const std::int32_t pointers[3] = { 0, 1, 2 };
  const std::int32_t rows[2] = { 2, 0 };
  const double stored[2] = { 7.0, 1.0 };
  std::int32_t types[4] = { 0, 2, 0, 1 };
  std::uint32_t counts[4] = { 0, 2, 0, 3 };
  std::int32_t references[4] = { -1, -1, -1, 2 };
  const ColumnKind kinds[4] = { ColumnKind::numeric, ColumnKind::orderedFactor,
                                ColumnKind::numeric, ColumnKind::categorical };

  bartcore_bridge::PredictorDescription description() const {
    bartcore_bridge::PredictorDescription source;
    source.numRows = 3;
    source.numColumns = 4;
    source.denseValues = values;
    source.numDenseColumns = 2;
    source.denseCodes = codes;
    source.numDenseCodeColumns = 2;
    source.denseChannels = channels;
    source.numCscColumns = 2;
    source.cscColumnPointers = pointers;
    source.cscRowIndices = rows;
    source.cscValues = stored;
    source.columnSources = sources;
    source.columnTypes = types;
    source.categoryCounts = counts;
    source.referenceCodes = references;
    return source;
  }
};

// What a translated source reads, cell by cell, whichever block holds it.
void testTranslatedCells() {
  const double na = std::numeric_limits<double>::quiet_NaN();
  MixedSource mixed;
  std::vector<bartcore::xint_t> references;
  PredictorSource view = bartcore_bridge::translateSource(
    mixed.description(), mixed.kinds, 4, "e", references);
  // column 0 is double column 1 and column 1 code column 1, the index the two
  // share naming a different column of each block; the other block's column at
  // that index holds other values, so a column read in the wrong one shows
  const double expected[4][3] = {
    { -1.0, -2.0, -3.0 }, { 1.0, na, 0.0 }, { 0.0, 0.0, 7.0 }, { 1.0, 2.0, 2.0 }
  };
  bartcore::PredictorSourceColumns columns(view, mixed.kinds);
  bool matches = view.numRows == 3 && view.numColumns == 4;
  for (std::size_t j = 0; j < 4; ++j)
    for (std::size_t i = 0; i < 3; ++i) {
      double cell = columns.column(j).at(i);
      matches = matches && (std::isnan(expected[j][i])
                              ? std::isnan(cell) : cell == expected[j][i]);
    }
  check(matches, "bridge translate: every column reads in the block its "
                 "channel names");
  check(view.columnTypes == nullptr && view.categoryCounts == mixed.counts &&
          view.referenceCodes == references.data() &&
          references == std::vector<bartcore::xint_t>{ 0, 0, 0, 2 },
        "bridge translate: counts and references carry over, types do not");

  bartcore_bridge::PredictorDescription dense;
  dense.numRows = 3;
  dense.numColumns = dense.numDenseColumns = 2;
  dense.denseValues = mixed.values;
  references.clear();
  view = bartcore_bridge::translateSource(dense, mixed.kinds, 2, "e",
                                          references);
  check(view.isDenseBlock() && view.denseValues == mixed.values &&
          view.numRows == 3 && view.referenceCodes == nullptr &&
          references.empty(),
        "bridge translate: a plain matrix stays one block");
}

// Each way a description can fail to describe itself.
void testTranslateRefusals() {
  std::vector<bartcore::xint_t> references;
  auto refused = [&](const MixedSource& mixed, auto&& spoil,
                     const std::string& text, const char* what) {
    bartcore_bridge::PredictorDescription source = mixed.description();
    spoil(source);
    checkRefused(
      [&] {
        bartcore_bridge::translateSource(source, mixed.kinds, 4, "e",
                                         references);
      },
      DBARTS_INVALID_ARGUMENT, text, what);
  };
  using Source = bartcore_bridge::PredictorDescription;
  MixedSource mixed;
  refused(mixed, [](Source& s) { s.numColumns = 3; },
          "e: the source declares 3 columns; 4 are required",
          "bridge translate: the width is the entry's");
  refused(mixed, [](Source& s) { s.numDenseColumns = 1; },
          "e: source.columnSources[0] names dense column 1, past the source's "
          "own width",
          "bridge translate: a double column is bounded by its block");
  refused(mixed, [](Source& s) { s.numDenseCodeColumns = 1; },
          "e: source.columnSources[1] names code column 1, but the source "
          "declares 1",
          "bridge translate: a code column is bounded by its block");
  refused(mixed, [](Source& s) { s.numCscColumns = 1; },
          "e: source.columnSources[3] names CSC column 1, but the source "
          "declares 1",
          "bridge translate: a CSC column is bounded by the triple");
  refused(mixed, [](Source& s) { s.denseValues = nullptr; },
          "e: a dense-backed column names no denseValues",
          "bridge translate: the double block is needed");
  refused(mixed, [](Source& s) { s.denseCodes = nullptr; },
          "e: a factor column names no denseCodes",
          "bridge translate: the code block is needed");
  refused(mixed, [](Source& s) { s.cscRowIndices = nullptr; },
          "e: a CSC-backed column names an incomplete CSC triple",
          "bridge translate: the whole CSC triple is needed");
  auto keep = [](Source&) {};
  MixedSource badType;
  badType.types[2] = 3;
  refused(badType, keep,
          "e: source.columnTypes[2] is not one of DBARTS_COLUMN_ORDINAL, "
          "DBARTS_COLUMN_CATEGORICAL, DBARTS_COLUMN_ORDERED_FACTOR",
          "bridge translate: a column type is one of three");
  MixedSource badCount;
  badCount.counts[3] = bartcore::maxCategories + 1;
  refused(badCount, keep,
          "e: source.categoryCounts[3] exceeds the 65535 category limit",
          "bridge translate: a category count has a ceiling");
  MixedSource badReference;
  badReference.references[3] = static_cast<std::int32_t>(
    bartcore::maxCategories + 1);
  refused(badReference, keep,
          "e: source.referenceCodes[3] exceeds the 65535 category limit",
          "bridge translate: a reference code has a ceiling");
  MixedSource numericReference;
  numericReference.references[2] = 0;
  refused(numericReference, keep,
          "a sparse predictor column may declare a reference level only for a "
          "categorical predictor",
          "bridge translate: a numeric column declares no reference");
}

}  // namespace

void runBridgeCoreTests() {
  testRefuse();
  testTranslatedCells();
  testTranslateRefusals();
  Samplers samplers;
  testSamplerRefusals(samplers);
  testValueRefusals(samplers);
  printf("ok: shared refusals carry their status and whole text\n");
  printf("ok: a described predictor set reads as its blocks say\n");
}
