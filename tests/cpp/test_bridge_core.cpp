// The R-free half of the bridge: each shared refusal throws a Refusal carrying
// its status and its whole text, and lets through what it should, and the one
// translate stage reads a described predictor set in the blocks it names. The
// text is compared whole because a guard passes it on as it stands, on every
// surface.

#include "common.hpp"

#include <cstring>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>

#include "bridge_core.hpp"
#include "sampler_build.hpp"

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

/// Null values are a removal and no values are not, whether or not the buffer
/// ever held any.
void testAdoptVector() {
  const double values[] = {1.5, -2.0};
  std::vector<double> fresh;
  check(bartcore_bridge::adoptVector(fresh, nullptr, 0) == nullptr,
        "adopt: null values are a removal");
  const double* none = bartcore_bridge::adoptVector(fresh, values, 0);
  check(none != nullptr && none == fresh.data() && fresh.empty(),
        "adopt: no values in a new buffer are not a removal");
  const double* two = bartcore_bridge::adoptVector(fresh, values, 2);
  check(two == fresh.data() && fresh == std::vector<double>({1.5, -2.0}),
        "adopt: the values are the buffer's");
  check(bartcore_bridge::adoptVector(fresh, values, 0) != nullptr &&
          fresh.empty(),
        "adopt: no values in a used buffer are not a removal");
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
  checkRefused(sigma(*multinomial), DBARTS_UNSUPPORTED,
               "e: this response family fixes the residual standard deviation "
               "by definition; only gaussian and aft samplers carry a sigma "
               "to set",
               "bridge: a softmax has no sigma");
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
  checkAccepted([&] {
    bartcore_bridge::refuseBinaryWeightChange(*multinomial);
  }, "bridge: a softmax takes new weights, counts of its rows");

  checkAccepted([&] {
    bartcore_bridge::refuseBinomialResponseSwap(*gaussian, "e");
  }, "bridge: a response with no trials swaps");
  const std::vector<double> ones(n, 1.0);
  SamplerOptions onTrials;
  onTrials.trials = ones.data();
  auto binomial = samplers.single(ResponseFamily::logistic, onTrials);
  checkRefused([&] {
    bartcore_bridge::refuseBinomialResponseSwap(*binomial, "e");
  },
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
  const double infinite[3] = { inf, 0.0, -inf };
  checkRefused(nonFinite(infinite), DBARTS_INVALID_ARGUMENT,
               "e: offset contains non-finite values",
               "bridge: and so is an infinite value");

  auto hasNaN = [](const double* values) {
    return [values] {
      bartcore_bridge::refuseNaN(values, 3, "e", "testOffset");
    };
  };
  checkAccepted(hasNaN(infinite), "bridge: infinite test offsets pass");
  checkAccepted(hasNaN(nullptr), "bridge: no test offsets pass");
  checkRefused(hasNaN(missing), DBARTS_INVALID_ARGUMENT,
               "e: testOffset contains NaN values",
               "bridge: a NaN test offset in the last row is found");

  auto support = [](ResponseKind kind, std::vector<double> y) {
    return [kind, y] {
      bartcore_bridge::validateResponseSupport(kind, 3, y.data(), y.size(),
                                               "e");
    };
  };
  checkAccepted(support(ResponseKind::probit, { 0.0, 1.0 }),
                "bridge: 0/1 is a binary response");
  checkRefused(support(ResponseKind::logistic, { 0.0, 2.0 }),
               DBARTS_INVALID_ARGUMENT,
               "e: a binary (probit/logistic) response must be coded 0 or 1; "
               "fit family = \"gaussian\" for a continuous response",
               "bridge: a binary response is 0/1");
  const double two[2] = { 2.0, 2.0 };
  const double successes[2] = { 0.0, 2.0 };
  checkAccepted([&] {
    bartcore_bridge::validateResponseSupport(ResponseKind::logistic, 0,
                                             successes, 2, "e", two);
  }, "bridge: a logistic response with trials counts its successes");
  checkAccepted(support(ResponseKind::ordinal, { 1.0, 3.0 }),
                "bridge: an ordinal response in range passes");
  checkRefused(support(ResponseKind::ordinal, { 1.0, 4.0 }),
               DBARTS_INVALID_ARGUMENT,
               "e: an ordinal response must be an integer category index in "
               "[1, 3], the coding fixed when the sampler was created; make a "
               "new sampler to change the category set",
               "bridge: an ordinal response is a category index");
  checkRefused(support(ResponseKind::nbinom, { 1.0, -1.0 }),
               DBARTS_INVALID_ARGUMENT,
               "e: family \"nbinom\" requires a non-negative integer (count) "
               "response",
               "bridge: an nbinom response is a count");
  const std::string overCap =
    "e: family \"nbinom\" requires counts no larger than 1000000; the time a "
    "fit takes grows with its counts";
  checkAccepted(support(ResponseKind::nbinom, { bartcore::maximumCount }),
                "bridge: a count at the cap passes");
  checkRefused(support(ResponseKind::nbinom, { bartcore::maximumCount + 1 }),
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
  // where r is drawn its prior's bound, 138.2, stands for it
  const double ones[2] = { 1.0, 1.0 };
  auto drawnShape = [&](double weight) {
    return [&ones, weight] {
      const double counts[2] = { 1.0, weight };
      bartcore_bridge::refuseWeightedCountsOverCap("e", counts, ones, 2, -1.0,
                                                   true);
    };
  };
  checkAccepted(drawnShape(7180.0),
                "bridge: weighted counts under the cap pass at a drawn shape");
  checkRefused(drawnShape(7190.0), DBARTS_INVALID_ARGUMENT,
               "e: family \"nbinom\" requires 'weights' times (y + r) no larger "
               "than 1000000; each unit of a count is a Polya-Gamma draw per "
               "sweep",
               "bridge: weighted counts at a drawn shape read the prior's bound");

  auto policy = [](ResponseKind kind, double weight) {
    return [kind, weight] {
      bartcore_bridge::enforceBinaryWeightPolicy(kind, &weight, 1, "e");
    };
  };
  checkAccepted(policy(ResponseKind::gaussian, 0.5),
                "bridge: a gaussian weight is a precision");
  for (ResponseKind kind : { ResponseKind::gaussian, ResponseKind::studentT })
    checkRefused(policy(kind, -0.5), DBARTS_INVALID_ARGUMENT,
                 "gaussian case weights must be finite and non-negative: a "
                 "weight is a precision multiplier, sd_i = sigma / sqrt(w_i)",
                 "bridge: a negative gaussian weight is refused, whatever the "
                 "errors");
  checkAccepted(policy(ResponseKind::probit, 0.0),
                "bridge: a probit weight of 0 is a row out");
  checkRefused(policy(ResponseKind::probit, 0.5), DBARTS_INVALID_ARGUMENT,
               "probit models do not support weights other than 0 and 1, "
               "which mark rows in and out of the likelihood: a weighted "
               "probit has no tractable latent-variable form, and weighted "
               "binary regression is family = \"logistic\"",
               "bridge: a probit weight is 0 or 1");
  checkRefused(policy(ResponseKind::ordinal, 2.0), DBARTS_INVALID_ARGUMENT,
               "ordinal models do not support weights other than 0 and 1, "
               "which mark rows in and out of the likelihood: a weighted "
               "truncated-normal latent likelihood is not a coherent model",
               "bridge: an ordinal weight is 0 or 1");
  checkAccepted(policy(ResponseKind::logistic, 0.5),
                "bridge: a logistic count need not be whole");
  for (double weight : { -1.0, inf, nan })
    checkRefused(policy(ResponseKind::logistic, weight),
                 DBARTS_INVALID_ARGUMENT,
                 "logistic weights are observation counts and must be finite "
                 "and non-negative",
                 "bridge: a logistic weight is a count");
  checkRefused(policy(ResponseKind::logistic, bartcore::maximumCount + 1),
               DBARTS_INVALID_ARGUMENT,
               "e: family \"logistic\" requires 'weights' no larger than "
               "1000000; each unit of a count is a Polya-Gamma draw per sweep",
               "bridge: a logistic weight meets the cap");
  checkRefused(policy(ResponseKind::nbinom, 0.5), DBARTS_INVALID_ARGUMENT,
               "nbinom weights are observation counts and must be "
               "non-negative whole numbers; an exposure belongs in the offset "
               "as a log-exposure term",
               "bridge: an nbinom weight is a count");
  // such weights draw as none would, so a fit cannot tell a wrong answer
  for (ResponseKind kind : { ResponseKind::probit, ResponseKind::ordinal,
                             ResponseKind::nbinom, ResponseKind::multinomial })
    check(bartcore_bridge::dropsUnitWeights(kind),
          "bridge: weights all of 1 are dropped where they say nothing");
  for (ResponseKind kind : { ResponseKind::gaussian, ResponseKind::studentT,
                             ResponseKind::logistic, ResponseKind::aft })
    check(!bartcore_bridge::dropsUnitWeights(kind),
          "bridge: weights all of 1 are kept by the other kinds");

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
          "e: source.denseChannels[0] names dense column 1, past the source's "
          "own width",
          "bridge translate: a double column is bounded by its block");
  refused(mixed, [](Source& s) { s.numDenseCodeColumns = 1; },
          "e: source.denseChannels[1] names code column 1, but the source "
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
          "e: a code-backed column names no denseCodes",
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

/// A description of a small sampler, its arrays held beside it, for a test to
/// write over.
struct Described {
  static constexpr std::size_t numTest = 5;
  std::vector<double> x, y, binary, levels, status, testX, testOffset;
  std::vector<double> weights, offset;
  const std::uint32_t chainSeeds[2] = { 11u, 12u };
  dbarts_predictor_source source = DBARTS_PREDICTOR_SOURCE_INIT;
  dbarts_predictor_source testSource = DBARTS_PREDICTOR_SOURCE_INIT;
  dbarts_sampler_spec spec = DBARTS_SAMPLER_SPEC_INIT;
  bartcore_bridge::SpecExtension extension{};

  explicit Described(const Samplers& samplers)
      : x(samplers.x), y(samplers.y), binary(samplers.binary),
        levels(samplers.counts), status(samplers.binary), testX(numTest * p),
        testOffset(numTest), weights(n), offset(n) {
    for (std::size_t i = 0; i < n; ++i) {
      weights[i] = 1.0 + static_cast<double>(i % 3);
      offset[i] = x[i] * 0.25;
    }
    for (std::size_t i = 0; i < numTest; ++i) {
      testX[i] = x[i];
      testX[i + numTest] = x[i + n];
      testOffset[i] = static_cast<double>(i);
    }
    source.numRows = n;
    testSource.numRows = numTest;
    source.numColumns = testSource.numColumns = p;
    source.denseValues = x.data();
    testSource.denseValues = testX.data();
    spec.x = &source;
    spec.y = y.data();
    spec.sigmaEstimate = 0.7;
    spec.numTrees = 4;
    spec.numChains = 2;
    spec.chainSeeds = chainSeeds;
  }

  /// States \p family with a response it takes.
  void fit(int family) {
    spec.family = family;
    if (family == DBARTS_FAMILY_PROBIT || family == DBARTS_FAMILY_LOGISTIC ||
        family == DBARTS_FAMILY_NBINOM)
      spec.y = binary.data();
    if (family == DBARTS_FAMILY_ORDINAL) {
      spec.y = levels.data();
      spec.numCategories = 5;
    }
    if (family == DBARTS_FAMILY_AFT) spec.survivalStatus = status.data();
  }
};

/// The draws of a short run, every chain's, as one vector.
std::vector<double> drawsOf(SamplerBase& sampler, std::size_t numTestRows) {
  const std::size_t numSamples = 6;
  const std::size_t draws = numSamples * sampler.shape().numChains;
  Results results;
  results.numReportedLocations = sampler.shape().numReportedLocations;
  const std::size_t fits = draws * results.numReportedLocations;
  std::vector<double> values(draws + fits * (n + numTestRows));
  results.sigma = values.data();
  results.trainingFits = results.sigma + draws;
  if (numTestRows > 0) results.testFits = results.trainingFits + fits * n;
  sampler.run(4, numSamples, results);
  return values;
}

// Each field reaches the engine option it names. The bindings name every
// member, so a field appended to the struct fails this build until it is here.
void testSpecCoverage(const Samplers& samplers) {
  Described given(samplers);
  const double splits[p] = { 0.3, 0.7 };
  const std::uint32_t cuts[p] = { 21u, 22u };
  given.spec.maxNumCuts = cuts;
  given.spec.numCuts = 37;
  given.spec.useQuantiles = given.spec.sigmaIsFixed = given.spec.kIsDrawn = 1;
  given.spec.k = 1.7;
  given.spec.nodeScale = 0.9;
  given.spec.namedSd = 0.4;
  given.spec.kPriorDf = 1.2;
  given.spec.kPriorScale = 3.5;
  given.spec.numTrees = 6;
  given.spec.base = 0.91;
  given.spec.power = 1.6;
  given.spec.splitProbabilities = splits;
  given.spec.useDart = 1;
  given.spec.dartA = 0.6;
  given.spec.dartB = 1.4;
  given.spec.dartRho = 3.25;
  given.spec.dartAlpha = 1.1;
  given.spec.dartUpdateAlpha = 0;
  given.spec.dartUpdateDelay = 17;
  given.spec.numThreads = 3;
  given.spec.numThin = 5;
  given.spec.keepTrees = given.spec.verbose = 1;
  given.spec.numSamplesToStore = 13;
  given.spec.printEvery = 9;
  given.spec.singlePrecisionResidual = 1;
  given.spec.categoricalExhaustiveCap = 7;
  given.spec.testFitParallelCutoff = 123;
  given.spec.predictParallelCutoff = 456;
  given.spec.sparseDensityThreshold = 0.35;
  bartcore_bridge::SamplerBuild build;
  build.prepare(&given.spec, given.extension, "e");
  const bartcore::SamplerOptions& options = build.options();
  const auto& [structSize, x, y, trials, weights, weightsType, offset,
               survivalStatus, xTest, testOffset, numCuts, maxNumCuts,
               useQuantiles, family, sigmaEstimate, sigmaIsFixed, sigmaPriorDf,
               sigmaPriorScale, residualDf, numCategories, shape, k, nodeScale,
               namedSd, kIsDrawn, kPriorDf, kPriorScale, numTrees, base, power,
               splitProbabilities, useDart, dartA, dartB, dartRho, dartAlpha,
               dartUpdateAlpha, dartUpdateDelay, numChains, numThreads, numThin,
               keepTrees, numSamplesToStore, verbose, printEvery,
               singlePrecisionResidual, hasSeed, seed, chainSeeds,
               categoricalExhaustiveCap, testFitParallelCutoff,
               predictParallelCutoff, sparseDensityThreshold] = given.spec;
  check(options.maxNumCuts == numCuts &&
          options.maxNumCutsPerVariable == maxNumCuts &&
          options.useQuantiles == (useQuantiles != 0) &&
          options.predictors.denseValues == x->denseValues &&
          options.predictors.numRows == x->numRows,
        "spec coverage: the predictors and the cuts");
  check(options.sigmaIsFixed == (sigmaIsFixed != 0) && options.k == k &&
          options.nodeScale == nodeScale && options.namedSd == namedSd &&
          options.updateK == (kIsDrawn != 0) &&
          options.kHyperprior.degreesOfFreedom == kPriorDf &&
          options.kHyperprior.scale == kPriorScale,
        "spec coverage: sigma held, and the leaf prior");
  check(options.numTrees == numTrees && options.base == base &&
          options.power == power &&
          options.splitProbabilities == splitProbabilities &&
          options.useDart == (useDart != 0) && options.dart.betaA == dartA &&
          options.dart.betaB == dartB && options.dart.rho == dartRho &&
          options.dart.alpha == dartAlpha &&
          options.dart.updateAlpha == (dartUpdateAlpha != 0) &&
          options.dart.updateDelay == dartUpdateDelay,
        "spec coverage: the tree prior");
  check(options.numChains == numChains && options.numThreads == numThreads &&
          options.numThin == numThin &&
          options.keepTrees == (keepTrees != 0) &&
          options.numSamplesToStore == numSamplesToStore &&
          options.verbose == (verbose != 0) &&
          options.printEvery == printEvery &&
          options.fp32Residual == (singlePrecisionResidual != 0),
        "spec coverage: the run");
  check(options.categoricalExhaustiveCap == categoricalExhaustiveCap &&
          options.testFitParallelCutoff == testFitParallelCutoff &&
          options.predictParallelCutoff == predictParallelCutoff &&
          options.sparseDensityThreshold == sparseDensityThreshold,
        "spec coverage: the engine's limits");

  // the fields one family reads
  auto optionsOf = [&](int code, auto&& fill) {
    Described one(samplers);
    one.fit(code);
    fill(one.spec);
    bartcore_bridge::SamplerBuild built;
    built.prepare(&one.spec, one.extension, "e");
    return built.options();
  };
  check(optionsOf(DBARTS_FAMILY_STUDENT, [](auto& s) { s.residualDf = 6.5; })
            .residualDf == 6.5 &&
          std::isnan(optionsOf(DBARTS_FAMILY_GAUSSIAN, [](auto& s) {
            s.residualDf = 6.5;
          }).residualDf),
        "spec coverage: residualDf, under STUDENT alone");
  auto holdsSigma = [&](int code) {
    return optionsOf(code, [](auto& s) { s.sigmaIsFixed = 1; }).sigmaIsFixed;
  };
  check(holdsSigma(DBARTS_FAMILY_STUDENT) && holdsSigma(DBARTS_FAMILY_AFT) &&
          !holdsSigma(DBARTS_FAMILY_PROBIT),
        "spec coverage: sigmaIsFixed, where there is a sigma to draw");
  check(optionsOf(DBARTS_FAMILY_NBINOM, [](auto& s) { s.shape = 2.5; }).shape ==
          2.5, "spec coverage: shape");
  check(optionsOf(DBARTS_FAMILY_ORDINAL, [](auto&) {}).numCategories == 5,
        "spec coverage: numCategories");
  check(optionsOf(DBARTS_FAMILY_AFT, [](auto&) {}).survivalStatus != nullptr,
        "spec coverage: survivalStatus");
  const std::vector<double> four(n, 4.0);
  check(optionsOf(DBARTS_FAMILY_LOGISTIC, [](auto&) {}).trials == nullptr &&
          optionsOf(DBARTS_FAMILY_LOGISTIC, [&](auto& s) {
            s.trials = four.data();
          }).trials != nullptr,
        "spec coverage: trials");
  auto readingOf = [&](int code, int type) {
    return optionsOf(code, [type](auto& s) { s.weightsType = type; })
      .weightsReading;
  };
  check(readingOf(DBARTS_FAMILY_GAUSSIAN, DBARTS_WEIGHTS_FREQUENCY) ==
            bartcore::WeightsReading::frequency &&
          readingOf(DBARTS_FAMILY_STUDENT, DBARTS_WEIGHTS_FREQUENCY) ==
            bartcore::WeightsReading::frequency &&
          readingOf(DBARTS_FAMILY_NBINOM, DBARTS_WEIGHTS_PRECISION) ==
            bartcore::WeightsReading::frequency &&
          readingOf(DBARTS_FAMILY_PROBIT, DBARTS_WEIGHTS_FREQUENCY) ==
            bartcore::WeightsReading::precision &&
          readingOf(DBARTS_FAMILY_GAUSSIAN, DBARTS_WEIGHTS_PRECISION) ==
            bartcore::WeightsReading::precision &&
          readingOf(DBARTS_FAMILY_LOGISTIC, DBARTS_WEIGHTS_PRECISION) ==
            bartcore::WeightsReading::frequency,
        "spec coverage: weightsType, and counts where nothing else is read");

  // what the spec has no field for stays the engine's own
  bartcore::SamplerOptions plain;
  bartcore::SamplerOptions empty =
    optionsOf(DBARTS_FAMILY_GAUSSIAN, [](auto&) {});
  check(empty.birthOrDeathProbability == plain.birthOrDeathProbability &&
          empty.swapProbability == plain.swapProbability &&
          empty.changeProbability == plain.changeProbability &&
          empty.perturbProbability == plain.perturbProbability &&
          empty.perturbWidth == plain.perturbWidth &&
          empty.ruleGibbsProbability == plain.ruleGibbsProbability &&
          empty.birthProbability == plain.birthProbability &&
          empty.levelGibbs == plain.levelGibbs &&
          empty.rescaleTrees == plain.rescaleTrees &&
          empty.freshLatentsAfterChange == plain.freshLatentsAfterChange &&
          empty.gpMaxLeafSize == plain.gpMaxLeafSize &&
          empty.numVarianceTrees == 0 && empty.numBlocks == 0 &&
          empty.interactionMaxOrder == 0 && empty.activeRows == nullptr &&
          !empty.tooFewUnitsIn && !empty.gpLeaves && !empty.fp32Residual,
        "spec coverage: an empty extension adds nothing");
}

/// A generator per chain, as a description of \p seeds makes them.
bartcore_bridge::ChainRngs generatorsOf(const std::uint32_t (&seeds)[2]) {
  bartcore_bridge::ChainRngs rngs(2);
  for (std::size_t c = 0; c < 2; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], seeds[c]);
  }
  return rngs;
}

/// A forest's own moves, as the extension and as the engine state them.
constexpr bartcore_bridge::ForestMoves ownMoves = {
  0.9, 0.0, 0.1, 0.0, 0.0, 0.55, 3, bartcore_bridge::LEVEL_GIBBS_NEVER
};
MoveSettings ownMoveSettings() {
  MoveSettings settings;
  settings.birthOrDeathProbability = 0.9;
  settings.changeProbability = 0.1;
  settings.birthProbability = 0.55;
  settings.perturbWidth = 3;
  settings.levelGibbs = bartcore::LevelGibbsMode::off;
  return settings;
}

// Each field of the extension the options hold, the same way; those of the
// several forests and of a multinomial response are read off the built sampler
// (testForestRecords, testMultinomialRecord).
void testExtensionCoverage(const Samplers& samplers) {
  Described given(samplers);
  given.spec.numTrees = 6;
  const bartcore_bridge::ForestMoves moves = {
    0.31, 0.11, 0.21, 0.16, 0.21, 0.45, 8, bartcore_bridge::LEVEL_GIBBS_ALWAYS
  };
  const std::size_t covariates[1] = { 1 }, columns[2] = { 1, 0 };
  const std::size_t pairs[2] = { 0, 1 }, trees[2] = { 2, 4 };
  const std::int32_t blockOf[p] = { 0, 1 };
  const double lengthscales[1] = { 0.6 };
  const std::int8_t directions[p] = { 1, 0 };
  const std::uint8_t missingSeen[p] = { 1, 0 };
  const std::vector<std::vector<double>> points(p), mass(p);
  bartcore_bridge::SpecExtension& extension = given.extension;
  extension.leaf = { DBARTS_LEAF_GP, covariates, 1, lengthscales, 99,
                     directions, 1 };
  extension.columns = columns;
  extension.numColumns = 2;
  extension.interactions = { 3, pairs, 1 };
  extension.blocks = { 2, blockOf, trees };
  extension.moves = &moves;
  extension.skipsRescale = extension.skipsFreshLatents = 1;
  extension.variance = { 5, 0.8, 1.3, columns, 1, &ownMoves };
  extension.recreation.missingSeen = missingSeen;
  extension.recreation.cutGrid = { &points, &mass };
  extension.recreation.standardization.centers = lengthscales;
  extension.activeRows = given.status.data();
  extension.tooFewUnitsIn = 1;
  bartcore_bridge::SamplerBuild build;
  build.prepare(&given.spec, extension, "e");
  const bartcore::SamplerOptions& options = build.options();
  check(options.birthOrDeathProbability == 0.31 &&
          options.swapProbability == 0.11 &&
          options.changeProbability == 0.21 &&
          options.perturbProbability == 0.16 &&
          options.ruleGibbsProbability == 0.21 &&
          options.birthProbability == 0.45 && options.perturbWidth == 8 &&
          options.levelGibbs == bartcore::LevelGibbsMode::on &&
          !options.rescaleTrees,
        "extension coverage: the moves");
  check(!options.freshLatentsAfterChange,
        "extension coverage: the latents a change leaves");
  check(build.forestMoves().size() == 1 &&
          build.forestMoves()[0].perturbWidth == 8 &&
          build.varianceMoves().birthOrDeathProbability == 0.9 &&
          build.varianceMoves().levelGibbs == bartcore::LevelGibbsMode::off,
        "extension coverage: a forest states its own moves or takes the "
        "sampler's");
  check(options.gpLeaves && options.leafCovariateColumns == covariates &&
          options.numLeafCovariates == 1 &&
          options.gpLengthscales == lengthscales &&
          options.gpMaxLeafSize == 99 &&
          options.monotoneDirections == directions &&
          options.monotonePrior == 1,
        "extension coverage: the leaves");
  check(options.forestColumns == columns && options.numForestColumns == 2 &&
          options.interactionMaxOrder == 3 &&
          options.interactionForbiddenPairs == pairs &&
          options.interactionNumForbiddenPairs == 1 && options.numBlocks == 2 &&
          options.blockOfColumn == blockOf && options.blockTreeCounts == trees,
        "extension coverage: the forest's bounds");
  check(options.numVarianceTrees == 5 && options.varianceBase == 0.8 &&
          options.variancePower == 1.3 &&
          options.varianceForestColumns == columns &&
          options.numVarianceForestColumns == 1,
        "extension coverage: the variance forest");
  check(options.missingSeen == missingSeen &&
          options.suppliedCutGrid.points == &points &&
          options.suppliedCutGrid.mass == &mass &&
          options.suppliedStandardization.centers == lengthscales &&
          options.activeRows == given.status.data() && options.tooFewUnitsIn,
        "extension coverage: what only R states");
}

// A record of a forest that states its trees and their prior alone.
bartcore_bridge::ForestRecord forestRecord(std::size_t numTrees, double base,
                                           double power) {
  bartcore_bridge::ForestRecord record = {};
  record.numTrees = numTrees;
  record.base = base;
  record.power = power;
  return record;
}

// Each field of a forest's record, and what a re-creation states of several
// forests, reaches the sampler finish() makes: its draws are those of the one
// the engine's factory makes of the same values.
void testForestRecords(const Samplers& samplers) {
  using bartcore_bridge::ForestRecord;
  Described given(samplers);
  std::vector<double> levels(2 * n), levelsByRow(2 * n);
  for (std::size_t i = 0; i < n; ++i) {
    levels[i] = levelsByRow[2 * i] = 1.0 - given.binary[i];
    levels[i + n] = levelsByRow[2 * i + 1] = given.binary[i];
  }
  const std::size_t second[1] = { 1 }, pair[2] = { 0, 1 }, trees[2] = { 1, 3 };
  const std::int32_t blockOf[p] = { 1, 0 };
  // the last two share one prior total, as forests that multiply nothing and
  // state no size do
  ForestRecord records[5] = {
    forestRecord(3, 0.9, 1.5), forestRecord(5, 0.8, 1.2),
    forestRecord(4, 0.95, 0.7), forestRecord(4, 0.95, 0.5),
    forestRecord(2, 0.7, 1.0)
  };
  records[0].sd = 0.4;
  records[0].updateAmplitude = 1;
  records[0].amplitudeDf = 3.0;
  records[0].columns = second;
  records[0].numColumns = 1;
  records[0].moves = &ownMoves;
  records[1].updateAmplitude = 1;
  records[1].kind = bartcore_bridge::FOREST_KIND_NUMERIC;
  records[1].basis = given.x.data();
  records[1].numBasisColumns = 1;
  records[1].interactions.maxOrder = 1;
  records[2].sdMultiple = 0.7;
  records[2].kind = bartcore_bridge::FOREST_KIND_LEVELS;
  records[2].basis = levels.data();
  records[2].numBasisColumns = 2;
  records[2].interactions = { 0, pair, 1 };
  records[3].blocks = { 2, blockOf, trees };
  const double basisScales[5] = { 0.0, 0.8, 0.0, 0.0, 0.0 };
  const double shares[5] = { 0.0, 0.0, 0.0, 0.2, 0.8 };
  given.extension.numForests = 5;
  given.extension.forests = records;
  given.extension.recreation.forestAnchor = 1.3;
  given.extension.recreation.forestUnit = 0.9;
  given.extension.recreation.basisScales = basisScales;
  given.extension.recreation.forestShares = shares;
  auto built = bartcore_bridge::buildSampler(&given.spec, given.extension, "e");

  AmplitudeSpec spec;
  spec.anchor = 1.3;
  spec.unit = 0.9;
  spec.forests.resize(5);
  for (std::size_t f = 0; f < 5; ++f) {
    spec.forests[f].forest.numTrees = records[f].numTrees;
    spec.forests[f].forest.base = records[f].base;
    spec.forests[f].forest.power = records[f].power;
    spec.forests[f].updateAmplitude = records[f].updateAmplitude != 0;
  }
  bartcore::ForestSpec* forests = spec.forests.data();
  forests[0].sd = 0.4;
  forests[0].amplitudeDf = 3.0;
  forests[0].forest.columns = second;
  forests[0].forest.numColumns = 1;
  forests[1].kind = bartcore::ForestKind::numeric;
  forests[1].basis = given.x.data();
  forests[1].basisScale = 0.8;
  forests[1].forest.interactionMaxOrder = 1;
  forests[2].sdMultiple = 0.7;
  forests[2].kind = bartcore::ForestKind::levels;
  forests[2].basis = levelsByRow.data();
  forests[2].numBasisColumns = 2;
  forests[2].forest.interactionForbiddenPairs = pair;
  forests[2].forest.interactionNumForbiddenPairs = 1;
  forests[3].share = 0.2;
  forests[3].forest.numBlocks = 2;
  forests[3].forest.blockOfColumn = blockOf;
  forests[3].forest.blockTreeCounts = trees;
  forests[4].share = 0.8;
  SamplerOptions options;
  options.numChains = 2;
  bartcore_bridge::ChainRngs rngs = generatorsOf(given.chainSeeds);
  std::unique_ptr<SamplerBase> direct = createAmplitudeSampler(
    given.x.data(), given.y.data(), n, p, nullptr, nullptr, 0.7,
    given.spec.sigmaPriorDf, given.spec.sigmaPriorScale, options, spec,
    rngs.data());
  std::vector<MoveSettings> moves(5);
  moves[0] = ownMoveSettings();
  direct->setMoveSettings(moves, nullptr);
  check(drawsOf(*built->sampler, 0) == drawsOf(*direct, 0),
        "extension coverage: the records of several forests");
}

// The same of a multinomial response's record, with the one forest's columns
// and moves, which every category's takes.
void testMultinomialRecord(const Samplers& samplers) {
  Described given(samplers);
  std::vector<int> counts(samplers.categoryCounts), trials(samplers.trials);
  counts[3] += 2;
  trials[3] += 2;
  std::vector<double> offset(2 * n), testOffset(2 * Described::numTest);
  for (std::size_t i = 0; i < 2 * n; ++i) offset[i] = 0.5 * given.x[i];
  for (std::size_t i = 0; i < testOffset.size(); ++i)
    testOffset[i] = 0.1 * static_cast<double>(i);
  const std::size_t second[1] = { 1 };
  given.spec.family = DBARTS_FAMILY_MULTINOMIAL;
  given.spec.numCategories = 2;
  given.spec.weights = given.weights.data();
  given.spec.xTest = &given.testSource;
  given.extension.columns = second;
  given.extension.numColumns = 1;
  given.extension.forestMoves = &ownMoves;
  given.extension.multinomial = { counts.data(), trials.data(), offset.data(),
                                  testOffset.data() };
  auto built = bartcore_bridge::buildSampler(&given.spec, given.extension, "e");

  MultinomialSpec spec;
  spec.numCategories = 2;
  spec.counts = counts.data();
  spec.trials = trials.data();
  spec.offset = offset.data();
  spec.weights = given.weights.data();
  spec.forest.numTrees = 4;
  spec.forest.columns = second;
  spec.forest.numColumns = 1;
  SamplerOptions options;
  options.numChains = 2;
  bartcore_bridge::ChainRngs rngs = generatorsOf(given.chainSeeds);
  std::unique_ptr<SamplerBase> direct = createMultinomialSampler(
    given.x.data(), n, p, options, spec, rngs.data());
  direct->setMoveSettings({ ownMoveSettings(), ownMoveSettings() }, nullptr);
  bartcore::PredictorSource test;
  test.numRows = Described::numTest;
  test.numColumns = p;
  test.denseValues = given.testX.data();
  direct->setTestData(test);
  direct->capabilities().countsCoupling->setCategoryTestOffset(
    testOffset.data());
  check(drawsOf(*built->sampler, Described::numTest) ==
          drawsOf(*direct, Described::numTest),
        "extension coverage: a multinomial response's record");
}

// A description's sampler is the one the engine's factory makes of the same
// values: what the options do not hold - the response, the weights, the
// offsets, sigma and its prior, the seeds - reaches it in its own place.
void testBuiltSampler(const Samplers& samplers) {
  Described given(samplers);
  given.spec.weights = given.weights.data();
  given.spec.offset = given.offset.data();
  given.spec.xTest = &given.testSource;
  given.spec.testOffset = given.testOffset.data();
  given.spec.sigmaPriorDf = 5.0;
  given.spec.sigmaPriorScale = 0.3;
  // unread beside chainSeeds
  given.spec.hasSeed = 1;
  given.spec.seed = 99u;
  auto built = bartcore_bridge::buildSampler(&given.spec, given.extension, "e");

  bartcore::SamplerOptions options;
  options.numTrees = 4;
  options.numChains = 2;
  bartcore_bridge::ChainRngs rngs = generatorsOf(given.chainSeeds);
  std::unique_ptr<SamplerBase> direct = createSampler(
    given.x.data(), given.y.data(), n, p, given.weights.data(),
    given.offset.data(), ResponseFamily::gaussian, 0.7, 5.0, 0.3, options,
    rngs.data());
  bartcore::PredictorSource test;
  test.numRows = Described::numTest;
  test.numColumns = p;
  test.denseValues = given.testX.data();
  direct->setTestData(test);
  direct->setTestOffset(given.testOffset.data());
  check(drawsOf(*built->sampler, Described::numTest) ==
          drawsOf(*direct, Described::numTest),
        "spec build: the sampler the engine's own factory makes");

  // the arrays a later set copies into are the holder's, at full size
  Described bare(samplers);
  bare.spec.xTest = &bare.testSource;
  auto held = bartcore_bridge::buildSampler(&bare.spec, bare.extension, "e");
  check(held->ownedResponse == bare.y && held->ownedWeights.size() == n &&
          held->ownedOffset.size() == n &&
          held->ownedTestOffset.size() == Described::numTest,
        "spec build: every buffer is sized, filled or not");

  // an ordinal response's levels count from 0 in the header and from 1 in R,
  // and the engine is handed the same ones either way
  auto ordinal = [&](bool fromOne) {
    Described one(samplers);
    one.fit(DBARTS_FAMILY_ORDINAL);
    one.extension.levelsCountFromOne = fromOne;
    if (fromOne) for (double& level : one.levels) level += 1.0;
    auto holder = bartcore_bridge::buildSampler(&one.spec, one.extension, "e");
    return std::pair(holder->ownedResponse, drawsOf(*holder->sampler, 0));
  };
  auto fromZero = ordinal(false);
  check(fromZero == ordinal(true) &&
          *std::ranges::min_element(fromZero.first) == 1.0,
        "spec build: an ordinal response, counted either way");

  // one seed draws each chain's, the first chain's whatever the count
  auto seeded = [&](std::size_t numChains) {
    Described one(samplers);
    one.spec.chainSeeds = nullptr;
    one.spec.hasSeed = 1;
    one.spec.seed = 0u;
    one.spec.numChains = numChains;
    auto holder = bartcore_bridge::buildSampler(&one.spec, one.extension, "e");
    return drawsOf(*holder->sampler, 0);
  };
  std::vector<double> single = seeded(1), several = seeded(3);
  check(std::equal(single.begin(), single.begin() + 6, several.begin()) &&
          !std::equal(several.begin(), several.begin() + 6,
                      several.begin() + 6),
        "spec build: one chain under a seed is the first of several");

  // several forests each state their own trees, and the spec's are not read
  bartcore_bridge::ForestRecord forests[2] = {};
  for (bartcore_bridge::ForestRecord& forest : forests) {
    forest.numTrees = 3;
    forest.base = 0.9;
    forest.power = 1.5;
    forest.updateAmplitude = 1;
  }
  forests[1].kind = bartcore_bridge::FOREST_KIND_NUMERIC;
  forests[1].basis = samplers.x.data();
  forests[1].numBasisColumns = 1;
  auto coupled = [&](std::size_t numTrees, double base, double power) {
    Described two(samplers);
    two.spec.numTrees = numTrees;
    two.spec.base = base;
    two.spec.power = power;
    two.extension.numForests = 2;
    two.extension.forests = forests;
    auto holder = bartcore_bridge::buildSampler(&two.spec, two.extension, "e");
    check(holder->ownedForestWeights.size() == 2,
          "spec build: a weight slot for each forest");
    return drawsOf(*holder->sampler, 0);
  };
  check(coupled(0, 0.0, 0.0) == coupled(50, 0.5, 3.0),
        "spec build: the one forest's fields are not read beside several");
}

// A description is read at the size its caller compiled: what lies past it is
// zero, and what lies past the library's own must be.
void testSizedRead() {
  struct First { std::size_t structSize; double a, b; };
  struct Later { std::size_t structSize; double a, b, c; };
  auto thing = [](std::size_t knownSize, bool hasInitEntry) {
    return bartcore_bridge::SizedStruct{ "thing", "THING_INIT", hasInitEntry,
                                         knownSize, sizeof(First) };
  };
  auto read = [&](auto& known, const auto& given, std::size_t structSize,
                  bool hasInitEntry = true) {
    auto sized = given;
    sized.structSize = structSize;
    bartcore_bridge::readSizedStruct(
      &known, thing(sizeof known, hasInitEntry), &sized, "given", "e");
  };
  Later known{ 0, 9.0, 9.0, 9.0 };
  // the caller's c is past the size it states, so it is never read
  read(known, Later{ 0, 1.0, 2.0, 3.0 }, sizeof(First));
  check(known.structSize == sizeof(Later) && known.a == 1.0 &&
          known.b == 2.0 && known.c == 0.0,
        "sized read: a field past the caller's size is zero");
  First older{};
  checkAccepted([&] { read(older, Later{ 0, 1.0, 2.0, 0.0 }, sizeof(Later)); },
                "sized read: a larger struct asking for nothing new passes");
  check(older.b == 2.0 && older.structSize == sizeof(First),
        "sized read: and is read as far as it is known");
  Later asks{ 0, 1.0, 2.0, 0.0 };
  reinterpret_cast<unsigned char*>(&asks.c)[3] = 1;
  checkRefused([&] { read(older, asks, sizeof(Later)); }, DBARTS_UNSUPPORTED,
               "e: given is larger than this build knows and byte 3 past its "
               "end is not zero",
               "sized read: a larger struct asking for something is refused");
  asks.structSize = sizeof(Later);
  First outputs{};
  check(bartcore_bridge::readKnownFields(&outputs, thing(sizeof outputs, true),
                                         &asks, "given", "e") ==
            sizeof(Later) && outputs.a == 1.0 && outputs.b == 2.0 &&
          outputs.structSize == sizeof(First),
        "sized read: and is passed by where its fields ask for nothing");
  checkRefused([&] { read(older, asks, 0); }, DBARTS_INVALID_ARGUMENT,
               "e: given.structSize is 0 - set it to sizeof(thing) (e.g. thing "
               "s = THING_INIT, or thing_init(&s, sizeof s))",
               "sized read: a size no one set");
  checkRefused([&] { read(older, asks, 0, false); }, DBARTS_INVALID_ARGUMENT,
               "e: given.structSize is 0 - set it to sizeof(thing) (e.g. thing "
               "s = THING_INIT)",
               "sized read: a size no one set, where no entry sets it");
  checkRefused([&] { read(older, asks, sizeof(First) - 8); },
               DBARTS_INVALID_ARGUMENT,
               "e: structSize 16 is smaller than any thing",
               "sized read: a size below the first release's");
  checkRefused([] {
    bartcore_bridge::SamplerBuild().prepare(nullptr, {}, "e");
  }, DBARTS_INVALID_ARGUMENT, "e: spec is NULL", "sized read: no spec");

  // a predictor source is read by the same rule
  struct {
    dbarts_predictor_source known;
    std::size_t appended;
  } longer = { DBARTS_PREDICTOR_SOURCE_INIT, 0 };
  longer.known.structSize = sizeof longer;
  longer.known.numRows = 3;
  auto describe = [&] {
    return bartcore_bridge::describeSource(&longer.known, "e");
  };
  check(describe().numRows == 3,
        "sized read: a longer source asking for nothing new passes");
  longer.appended = 1;
  checkRefused(describe, DBARTS_UNSUPPORTED,
               "e: source is larger than this build knows and byte 0 past its "
               "end is not zero",
               "sized read: and one asking for something is refused");
  longer.known.structSize = sizeof(dbarts_predictor_source) - 1;
  checkRefused(describe, DBARTS_INVALID_ARGUMENT,
               "e: structSize " +
                 std::to_string(sizeof(dbarts_predictor_source) - 1) +
                 " is smaller than any dbarts_predictor_source",
               "sized read: a source's size below the first release's");
}

// Every refusal of a description, at prepare() and so ahead of any seed, with
// its status and whole text; beside each the neighbor it must let through is
// the description the others start from.
void testCreationRefusals(const Samplers& samplers) {
  auto prepared = [&](auto&& spoil) {
    return [&samplers, spoil] {
      Described given(samplers);
      spoil(given);
      bartcore_bridge::SamplerBuild().prepare(&given.spec, given.extension,
                                              "e");
    };
  };
  auto invalid = [&](const std::string& text, auto&& spoil) {
    checkRefused(prepared(spoil), DBARTS_INVALID_ARGUMENT, text,
                 text.c_str());
  };
  auto unsupported = [&](const std::string& text, auto&& spoil) {
    checkRefused(prepared(spoil), DBARTS_UNSUPPORTED, text, text.c_str());
  };
  for (int family : { DBARTS_FAMILY_GAUSSIAN, DBARTS_FAMILY_PROBIT,
                      DBARTS_FAMILY_LOGISTIC, DBARTS_FAMILY_AFT,
                      DBARTS_FAMILY_ORDINAL, DBARTS_FAMILY_NBINOM,
                      DBARTS_FAMILY_STUDENT })
    checkAccepted(prepared([=](Described& d) { d.fit(family); }),
                  "creation: each family's plain description passes");

  invalid("e: family 0 (AUTO) is not a family; state a dbarts_family from "
          "GAUSSIAN to STUDENT",
          [](Described& d) { d.spec.family = DBARTS_FAMILY_AUTO; });
  unsupported("e: this build creates no multinomial sampler from C",
              [](Described& d) { d.spec.family = DBARTS_FAMILY_MULTINOMIAL; });
  unsupported("e: family 9 is not one this build creates",
              [](Described& d) { d.spec.family = 9; });
  unsupported("e: family -1 is not one this build creates",
              [](Described& d) { d.spec.family = -1; });

  // the predictors
  invalid("e: the predictor source cannot be NULL",
          [](Described& d) { d.spec.x = nullptr; });
  invalid("e: x must have at least one row and one column",
          [](Described& d) { d.source.numRows = 0; });
  invalid("e: predictor 1 (counted from 0) must have from 1 to 65533 cuts",
          [](Described& d) {
    static const std::uint32_t cuts[p] = { 10u, 0u };
    d.spec.maxNumCuts = cuts;
  });
  invalid("e: predictor 0 (counted from 0) must have from 1 to 65533 cuts",
          [](Described& d) { d.spec.numCuts = 65535u; });
  invalid("e: test column 1 (counted from 0) has missing values but the "
          "training column had none, so no rule routes them",
          [](Described& d) {
    d.testX[Described::numTest] = nan;
    d.spec.xTest = &d.testSource;
  });
  checkAccepted(prepared([](Described& d) {
    d.testX[0] = d.x[7] = nan;
    d.spec.xTest = &d.testSource;
  }), "creation: a missing test value passes where training had one");
  invalid("ordered factor predictors must hold integer level codes in "
          "[0, 65534)", [](Described& d) {
    static const int types[p] = { DBARTS_COLUMN_ORDINAL,
                                  DBARTS_COLUMN_ORDERED_FACTOR };
    d.source.columnTypes = types;
  });
  // told against the levels declared, where some are
  invalid("ordered factor predictors must hold integer level codes in [0, 2)",
          [](Described& d) {
    static const int types[p] = { DBARTS_COLUMN_ORDINAL,
                                  DBARTS_COLUMN_ORDERED_FACTOR };
    static const std::uint32_t counts[p] = { 0, 2 };
    d.source.columnTypes = types;
    d.source.categoryCounts = counts;
    std::fill(d.x.begin() + n, d.x.end(), 0.0);
    d.x[n + 1] = 5.0;
  });
  invalid("categorical predictors must hold integer category codes in "
          "[0, 65535)", [](Described& d) {
    static const int types[p] = { DBARTS_COLUMN_ORDINAL,
                                  DBARTS_COLUMN_CATEGORICAL };
    d.source.columnTypes = types;
  });
  invalid("e: the compressed sparse categorical column 0 (counted from 0) "
          "needs its categoryCounts and a referenceCodes below it",
          [](Described& d) {
    static const int types[p] = { DBARTS_COLUMN_CATEGORICAL,
                                  DBARTS_COLUMN_ORDINAL };
    static const int pointers[2] = { 0, 0 };
    static const int rows[1] = { 0 };
    static const double values[1] = { 0.0 };
    static const std::int32_t sources[p] = { -1, 0 };
    d.source.columnTypes = types;
    d.source.columnSources = sources;
    d.source.numCscColumns = 1;
    d.source.cscColumnPointers = pointers;
    d.source.cscRowIndices = rows;
    d.source.cscValues = values;
  });

  // the response and what rides beside it
  invalid("e: the response is NULL", [](Described& d) { d.spec.y = nullptr; });
  invalid("e: the response must be finite", [](Described& d) { d.y[3] = inf; });
  invalid("e: trials is read under DBARTS_FAMILY_LOGISTIC only; family 2 takes "
          "no trial counts", [](Described& d) {
    d.fit(DBARTS_FAMILY_PROBIT);
    d.spec.trials = d.weights.data();
  });
  invalid("e: trials is read under DBARTS_FAMILY_LOGISTIC only; family 6 takes "
          "no trial counts", [](Described& d) {
    d.fit(DBARTS_FAMILY_NBINOM);
    d.spec.trials = d.weights.data();
  });
  invalid("e: trials must be non-negative whole numbers", [](Described& d) {
    d.fit(DBARTS_FAMILY_LOGISTIC);
    d.weights[2] = 1.5;
    d.spec.trials = d.weights.data();
  });
  checkAccepted(prepared([](Described& d) {
    d.fit(DBARTS_FAMILY_LOGISTIC);
    d.spec.trials = d.weights.data();
  }), "creation: trials pass under logistic");
  invalid("e: an ordinal response needs numCategories of at least 2",
          [](Described& d) {
    d.fit(DBARTS_FAMILY_ORDINAL);
    d.spec.numCategories = 1;
  });
  // the header counts an ordinal response's levels from 0, R from 1
  const std::string levelRange =
    "e: an ordinal response must be an integer category index in [0, 4]";
  invalid(levelRange, [](Described& d) {
    d.fit(DBARTS_FAMILY_ORDINAL);
    d.levels[1] = 5.0;
  });
  invalid(levelRange, [](Described& d) {
    d.fit(DBARTS_FAMILY_ORDINAL);
    d.levels[1] = -1.0;
  });
  invalid("e: an ordinal response must be an integer category index in [1, 5], "
          "the coding fixed when the sampler was created; make a new sampler to "
          "change the category set", [](Described& d) {
    d.fit(DBARTS_FAMILY_ORDINAL);
    d.extension.levelsCountFromOne = 1;
    d.levels[1] = 0.0;
  });
  invalid("e: family \"nbinom\" requires a fixed 'shape' no larger than "
          "1000000; each unit of the shape is a Polya-Gamma draw per row per "
          "sweep", [](Described& d) {
    d.fit(DBARTS_FAMILY_NBINOM);
    d.spec.shape = bartcore::maximumCount + 1;
  });
  invalid("aft (survival) models require a status vector", [](Described& d) {
    d.spec.family = DBARTS_FAMILY_AFT;
  });
  invalid("survival status must be 0 (censored) or 1 (event)",
          [](Described& d) {
    d.fit(DBARTS_FAMILY_AFT);
    d.status[4] = nan;
  });
  unsupported("aft (survival) models do not support case weights",
              [](Described& d) {
    d.fit(DBARTS_FAMILY_AFT);
    d.spec.weights = d.weights.data();
  });
  invalid("e: weightsType 3 is not a dbarts_weights_type", [](Described& d) {
    d.spec.weights = d.weights.data();
    d.spec.weightsType = 3;
  });
  invalid("e: weights.type = \"precision\" needs a residual scale, and "
          "family 3 has none: its weights count identical observations or, at "
          "0 and 1, mark rows in and out", [](Described& d) {
    d.fit(DBARTS_FAMILY_LOGISTIC);
    d.spec.weights = d.weights.data();
  });
  invalid("e: offset contains non-finite values", [](Described& d) {
    d.offset[0] = nan;
    d.spec.offset = d.offset.data();
  });
  for (double value : { inf, -inf })
    invalid("e: offset contains non-finite values", [=](Described& d) {
      d.offset[0] = value;
      d.spec.offset = d.offset.data();
    });
  auto withTestOffset = [](double value) {
    return [=](Described& d) {
      d.testOffset[0] = value;
      d.spec.xTest = &d.testSource;
      d.spec.testOffset = d.testOffset.data();
    };
  };
  invalid("e: testOffset contains NaN values", withTestOffset(nan));
  for (double value : { inf, -inf })
    checkAccepted(prepared(withTestOffset(value)),
                  "creation: an infinite test offset passes, as a later set's "
                  "does");
  invalid("e: testOffset is given and xTest has no rows", [](Described& d) {
    d.spec.testOffset = d.testOffset.data();
  });

  // the priors and the run: one number each, at the edge of what is allowed
  auto number = [&](const std::string& text, auto field, auto value) {
    invalid("e: " + text, [=](Described& d) { d.spec.*field = value; });
  };
  using Spec = dbarts_sampler_spec;
  for (int family : { DBARTS_FAMILY_GAUSSIAN, DBARTS_FAMILY_STUDENT,
                      DBARTS_FAMILY_AFT })
    invalid("e: a gaussian, Student-t or aft sampler needs a finite positive "
            "sigmaEstimate", [=](Described& d) {
      d.fit(family);
      d.spec.sigmaEstimate = 0.0;
    });
  for (int family : { DBARTS_FAMILY_PROBIT, DBARTS_FAMILY_LOGISTIC,
                      DBARTS_FAMILY_ORDINAL, DBARTS_FAMILY_NBINOM })
    checkAccepted(prepared([=](Described& d) {
      d.fit(family);
      d.spec.sigmaEstimate = nan;
    }), "creation: a family with no residual scale reads no sigmaEstimate");
  const char* const sigmaPrior =
    "sigmaPriorDf must be finite and positive, and sigmaPriorScale not "
    "negative";
  number(sigmaPrior, &Spec::sigmaPriorDf, 0.0);
  number(sigmaPrior, &Spec::sigmaPriorScale, -1.0);
  invalid("e: residualDf must be positive to fix the degrees of freedom, or 0 "
          "to estimate them", [](Described& d) {
    d.fit(DBARTS_FAMILY_STUDENT);
    d.spec.residualDf = -1.0;
  });
  checkAccepted(prepared([](Described& d) { d.spec.residualDf = -1.0; }),
                "creation: a gaussian response reads no residualDf");
  number("k must be positive", &Spec::k, 0.0);
  number("nodeScale must be finite and positive", &Spec::nodeScale, inf);
  number("namedSd must be finite and positive, or 0 for none", &Spec::namedSd,
         -0.5);
  invalid("e: a drawn k needs a finite positive kPriorDf and a positive "
          "kPriorScale", [](Described& d) {
    d.spec.kIsDrawn = 1;
    d.spec.kPriorDf = 0.0;
  });
  number("numTrees must be at least 1", &Spec::numTrees, std::size_t(0));
  number("base must be in (0, 1)", &Spec::base, 1.0);
  number("power must be positive", &Spec::power, 0.0);
  static const double unfair[][p] = {
    { 1.5, -0.5 }, { 0.5, 0.5 + 1e-7 }, { 0.0, 0.0 }, { 1.0, inf }
  };
  for (const double (&splits)[p] : unfair)
    invalid("e: splitProbabilities must not be negative and must sum to 1",
            [&](Described& d) { d.spec.splitProbabilities = splits; });
  checkAccepted(prepared([](Described& d) {
    static const double splits[p] = { 0.5, 0.5 + 1e-9 };
    d.spec.splitProbabilities = splits;
  }), "creation: split probabilities summing to 1 but for rounding pass");
  const char* const dirichlet =
    "e: dartA, dartB, dartRho and dartAlpha must be finite and positive, but "
    "for a dartRho of 0, which stands for the number of columns";
  invalid(dirichlet, [](Described& d) {
    d.spec.useDart = 1;
    d.spec.dartB = 0.0;
  });
  for (double rho : { -1.0, nan, inf })
    invalid(dirichlet, [=](Described& d) {
      d.spec.useDart = 1;
      d.spec.dartRho = rho;
    });
  checkAccepted(prepared([](Described& d) { d.spec.useDart = 1; }),
                "creation: a dartRho of 0 passes");
  // the variance forest's trees share the residual prior's mean, which is
  // finite above df 2 alone
  const bartcore_bridge::VarianceRecord twoTrees = { 2, 0.9, 1.5, nullptr, 0,
                                                     nullptr };
  invalid("e: a variance forest of 2 trees needs sigmaPriorDf above 2",
          [=](Described& d) {
    d.extension.variance = twoTrees;
    d.spec.sigmaPriorDf = 2.0;
  });
  checkAccepted(prepared([=](Described& d) {
    d.extension.variance = twoTrees;
    d.extension.variance.numTrees = 1;
    d.spec.sigmaPriorDf = 2.0;
  }), "creation: one variance tree takes df 2");
  number("numChains must be at least 1", &Spec::numChains, std::size_t(0));
  number("numThreads must be at least 1", &Spec::numThreads, std::size_t(0));
  number("numThin must be at least 1", &Spec::numThin, std::size_t(0));
  number("printEvery must be at least 1", &Spec::printEvery, std::size_t(0));
  number("keepTrees needs a numSamplesToStore of at least 1", &Spec::keepTrees,
         1);
  invalid("e: no seed: set spec.hasSeed and spec.seed, or spec.chainSeeds",
          [](Described& d) { d.spec.chainSeeds = nullptr; });
  number("categoricalExhaustiveCap must be from 2 to 30",
         &Spec::categoricalExhaustiveCap, std::size_t(31));
  number("sparseDensityThreshold must be in [0, 1]",
         &Spec::sparseDensityThreshold, 1.5);

  // what the extension adds
  static const std::int8_t rising[p] = { 1, 0 };
  invalid("e: 4 is not a dbarts_leaf_model",
          [](Described& d) { d.extension.leaf.model = 4; });
  invalid("e: -1 is not a dbarts_leaf_model",
          [](Described& d) { d.extension.leaf.model = -1; });
  const std::string directed =
    "e: monotoneDirections are given with DBARTS_LEAF_MONOTONE, and only then";
  invalid(directed, [](Described& d) {
    d.extension.leaf.monotoneDirections = rising;
  });
  invalid(directed, [](Described& d) {
    d.extension.leaf.model = DBARTS_LEAF_MONOTONE;
  });
  invalid("e: block tree counts must sum to numTrees", [](Described& d) {
    static const std::int32_t blockOf[p] = { 0, 1 };
    static const std::size_t trees[2] = { 1, 1 };
    d.extension.blocks = { 2, blockOf, trees };
  });
  unsupported("storage = \"single\" is not supported with a heteroscedastic "
              "variance forest", [=](Described& d) {
    d.extension.variance = twoTrees;
    d.spec.singlePrecisionResidual = 1;
  });
  const std::string single = "storage = \"single\" is currently supported only "
                             "for gaussian models with constant leaves "
                             "and no monotone constraint";
  for (int family : { DBARTS_FAMILY_PROBIT, DBARTS_FAMILY_AFT })
    unsupported(single, [=](Described& d) {
      d.fit(family);
      d.spec.singlePrecisionResidual = 1;
    });
  unsupported(single, [](Described& d) {
    d.extension.leaf.model = DBARTS_LEAF_MONOTONE;
    d.extension.leaf.monotoneDirections = rising;
    d.spec.singlePrecisionResidual = 1;
  });
  checkAccepted(prepared([](Described& d) {
    d.fit(DBARTS_FAMILY_STUDENT);
    d.spec.singlePrecisionResidual = 1;
  }), "creation: Student-t errors take the single-precision residual");
  auto severalForests = [](Described& d) {
    static const bartcore_bridge::ForestRecord forests[2] = {
      { 3, 0.9, 1.5, 0.0, 0.0, 1, 0.0, nullptr, 0, 0, nullptr, 0, {}, {},
        nullptr },
      { 3, 0.9, 1.5, 0.0, 0.0, 1, 0.0, nullptr, 0, 0, nullptr, 0, {}, {},
        nullptr }
    };
    d.extension.numForests = 2;
    d.extension.forests = forests;
  };
  auto offends = [&](const std::string& offender, auto&& spoil) {
    unsupported("a model of several forests does not support " + offender +
                  "; drop it or fit a single-forest model",
                [=](Described& d) {
      severalForests(d);
      spoil(d);
    });
  };
  checkAccepted(prepared(severalForests), "creation: several forests pass");
  auto refusesFamily = [&](int family, const std::string& reason) {
    unsupported("a model of several forests does not support " + reason,
                [=](Described& d) {
      severalForests(d);
      d.fit(family);
    });
  };
  refusesFamily(DBARTS_FAMILY_AFT,
                "an AFT (survival) response: it draws sigma, which the "
                "coupling pins, and its censoring status reaches no K-forest "
                "creation path");
  refusesFamily(DBARTS_FAMILY_ORDINAL,
                "an ordinal response: its threshold block is not shown to "
                "interleave with the amplitude block");
  refusesFamily(DBARTS_FAMILY_NBINOM,
                "a count (nbinom) response: its shape block is not shown to "
                "interleave with the amplitude block");
  offends("Student-t residuals",
          [](Described& d) { d.fit(DBARTS_FAMILY_STUDENT); });
  // a family's own scale is no offense: 3 under probit, pi sqrt(3) under
  // logistic
  for (auto [family, scale] :
       { std::pair(DBARTS_FAMILY_PROBIT, 3.0),
         std::pair(DBARTS_FAMILY_LOGISTIC,
                   std::numbers::pi * std::sqrt(3.0)) })
    checkAccepted(prepared([=](Described& d) {
      severalForests(d);
      d.fit(family);
      d.spec.nodeScale = scale;
    }), "creation: several forests take a binary family at its own scale");
  offends("a DART tree prior", [](Described& d) { d.spec.useDart = 1; });
  offends("a non-default leaf scale",
          [](Described& d) { d.spec.nodeScale = 0.6; });
  offends("test predictors",
          [](Described& d) { d.spec.xTest = &d.testSource; });
  checkAccepted(prepared([=](Described& d) {
    severalForests(d);
    static const std::uint32_t cuts[p] = { 10u, 11u };
    d.spec.maxNumCuts = cuts;
  }), "creation: several forests take per-column cut counts");
  invalid("a forest basis value is not finite", [](Described& d) {
    static const std::vector<double> basis(n, inf);
    static bartcore_bridge::ForestRecord forest;
    forest = forestRecord(3, 0.9, 1.5);
    forest.kind = bartcore_bridge::FOREST_KIND_NUMERIC;
    forest.basis = basis.data();
    forest.numBasisColumns = 1;
    d.extension.numForests = 1;
    d.extension.forests = &forest;
  });

  // what only a built sampler can say is refused by finish()
  auto build = [&](auto&& spoil) {
    return [&samplers, spoil] {
      Described given(samplers);
      spoil(given);
      bartcore_bridge::buildSampler(&given.spec, given.extension, "e");
    };
  };
  static const bartcore_bridge::ForestMoves changing = {
    0.6, 0.0, 0.4, 0.0, 0.0, 0.5, 1, 0
  };
  checkRefused(build([](Described& d) {
    d.extension.leaf.model = DBARTS_LEAF_MONOTONE;
    d.extension.leaf.monotoneDirections = rising;
    d.extension.moves = &changing;
  }), DBARTS_INVALID_ARGUMENT,
               "a monotone sampler proposes only birth and death moves: "
               "'proposal.probs' must give swap, change, perturb and "
               "rule_gibbs zero probability",
               "creation: a monotone sampler's mixture");
  checkRefused(build([=](Described& d) {
    d.fit(DBARTS_FAMILY_STUDENT);
    d.extension.variance = twoTrees;
  }), DBARTS_UNSUPPORTED,
               "invalid sampler specification: the leaf covariate designation "
               "is not one the leaf models can take, a monotone direction sits "
               "on a categorical predictor or beside leaf covariates, or a "
               "variance forest is combined with a family other than gaussian "
               "or aft, Student-t residuals, leaf covariates, or a monotone "
               "constraint",
               "creation: a composition the factory does not build");
}

}  // namespace

void runBridgeCoreTests() {
  testRefuse();
  testAdoptVector();
  testTranslatedCells();
  testTranslateRefusals();
  Samplers samplers;
  testSamplerRefusals(samplers);
  testValueRefusals(samplers);
  printf("ok: shared refusals carry their status and whole text\n");
  printf("ok: a described predictor set reads as its blocks say\n");
  testSizedRead();
  testSpecCoverage(samplers);
  testExtensionCoverage(samplers);
  testForestRecords(samplers);
  testMultinomialRecord(samplers);
  testBuiltSampler(samplers);
  testCreationRefusals(samplers);
  printf("ok: a described sampler is the engine's, or is refused\n");
}
