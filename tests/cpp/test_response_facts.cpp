// Each kind of response's row of facts (ResponseFacts) against what its class
// does and what the factories build for it. The columns weights and support
// are read past here only as far as a class shows them: which values a
// response or a weight may take is checked outside the engine.

#include "common.hpp"

#include <numbers>

namespace {

constexpr std::size_t factsN = 24, factsP = 2, factsCategories = 3;
constexpr double factsRawScale = 0.37804942330213542;

/// One response of each kind over the same rows, and what a factory needs to
/// be asked for it.
struct FactsData {
  std::vector<double> x, real, binary, category, count, someCensored,
    allCensored, trials;
  std::vector<int> categoryCounts, categoryTrials;

  FactsData()
    : x(factsN * factsP), real(factsN), binary(factsN), category(factsN),
      count(factsN), someCensored(factsN), allCensored(factsN, 0.0),
      trials(factsN, 2.0), categoryCounts(factsN * factsCategories, 0),
      categoryTrials(factsN, 1) {
    for (std::size_t i = 0; i < factsN; ++i) {
      x[i] = static_cast<double>((i * 7) % factsN) / factsN;
      x[factsN + i] = static_cast<double>((i * 5) % factsN) / factsN;
      real[i] = 5.0 * x[i] - 2.0 * x[factsN + i];
      binary[i] = static_cast<double>(i % 2);
      category[i] = static_cast<double>(1 + i % factsCategories);
      count[i] = static_cast<double>(2 + i % 5);
      someCensored[i] = i % 4 == 0 ? 0.0 : 1.0;
      categoryCounts[(i % factsCategories) * factsN + i] = 1;
    }
  }

  const double* response(ResponseKind kind) const {
    switch (responseFacts(kind).support) {
    case ResponseSupport::real: return real.data();
    case ResponseSupport::binary: return binary.data();
    case ResponseSupport::categoryIndex: return category.data();
    case ResponseSupport::count: return count.data();
    case ResponseSupport::categoryCounts: break;
    }
    return nullptr;
  }

  /// The class itself, its df or shape drawn where it has one.
  std::unique_ptr<ResponseModel> build(ResponseKind kind,
                                       const double* trialCounts) const {
    const double* y = response(kind);
    switch (kind) {
    case ResponseKind::gaussian:
      return std::make_unique<GaussianResponse>(y, nullptr, nullptr, factsN,
                                                1.0, 3.0, factsRawScale);
    case ResponseKind::studentT:
      return std::make_unique<TResponse>(y, nullptr, nullptr, factsN, 1.0, 3.0,
                                         factsRawScale, 0.0);
    case ResponseKind::probit:
      return std::make_unique<ProbitResponse>(y, nullptr, factsN);
    case ResponseKind::logistic:
      return std::make_unique<LogisticResponse>(y, nullptr, nullptr, factsN,
                                                trialCounts);
    case ResponseKind::aft:
      return std::make_unique<AFTResponse>(y, someCensored.data(), nullptr,
                                           factsN, 1.0, 3.0, factsRawScale);
    case ResponseKind::ordinal:
      return std::make_unique<OrdinalResponse>(y, nullptr, factsN,
                                               factsCategories);
    case ResponseKind::nbinom:
      return std::make_unique<NBResponse>(y, nullptr, factsN, 0.0);
    case ResponseKind::multinomial:
      return std::make_unique<MultinomialResponse>(factsN);
    }
    return nullptr;
  }
};

/// The kind in a failure's name, so that a mismatch identifies its row.
struct KindCheck {
  const char* kind;
  void operator()(bool holds, const char* what) const {
    char message[160];
    std::snprintf(message, sizeof message, "response facts, %s: %s", kind,
                  what);
    check(holds, message);
  }
};

struct NamedKind {
  ResponseKind kind;
  const char* name;
};
constexpr NamedKind everyKind[] = {
  {ResponseKind::gaussian, "gaussian"},
  {ResponseKind::studentT, "Student-t"},
  {ResponseKind::probit, "probit"},
  {ResponseKind::logistic, "logistic"},
  {ResponseKind::aft, "aft"},
  {ResponseKind::ordinal, "ordinal"},
  {ResponseKind::nbinom, "nbinom"},
  {ResponseKind::multinomial, "multinomial"}};
static_assert(std::size(everyKind) == numResponseKinds);

std::vector<double> copyOf(const double* values) {
  return values != nullptr ? std::vector<double>(values, values + factsN)
                           : std::vector<double>();
}

/// The transform and the residual scale, as a response just built states them.
void checkScales(const ResponseFacts& facts, ResponseModel& response,
                 ext_rng* rng, const KindCheck& expect) {
  double min = -1.0, max = -1.0;
  response.getScale(min, max);
  switch (facts.units) {
  case ResponseUnits::range:
    expect(max > min && response.fitScale() == max - min &&
             response.fitScale() != 1.0,
           "the fit's scale is the response's range");
    break;
  case ResponseUnits::countShift:
    expect(max == min + 1.0 && response.fitScale() == 1.0 &&
             response.fitShift() == min && min != 0.0,
           "the transform is a shift alone");
    break;
  case ResponseUnits::none:
    expect(min == 0.0 && max == 0.0 && response.fitScale() == 1.0 &&
             response.fitShift() == 0.0,
           "there is no transform");
    break;
  }
  expect((response.sigmaScale() != 1.0) == facts.hasResidualScale &&
           (response.initialSigma() != 1.0) == facts.hasResidualScale,
         "sigma has a scale and a start of its own exactly where the row "
         "says");
  std::vector<double> fits(factsN, 0.0);
  expect((response.drawSigma(rng, fits.data(), 0.7) != 0.7) ==
           facts.hasResidualScale,
         "sigma is drawn exactly where the row says");
}

/// The latents and the precisions across one augmentation draw.
void checkAugmentation(const ResponseFacts& facts, ResponseModel& response,
                       ext_rng* rng, const KindCheck& expect) {
  std::vector<double> fits(factsN, 0.0);
  std::vector<double> latentsBefore = copyOf(response.latents());
  std::vector<double> weightsBefore = copyOf(response.workingWeights());
  response.refreshLatents(rng, fits.data(), 0.7);
  bool holdsLatents = facts.latent != Augmentation::none;
  bool latentsArePrecisions = facts.latent == Augmentation::polyaGamma ||
                              facts.latent == Augmentation::gammaMixture;
  expect((response.latents() != nullptr) == holdsLatents &&
           (copyOf(response.latents()) != latentsBefore) == holdsLatents,
         "latents are held and drawn exactly where the row names some");
  expect((copyOf(response.workingWeights()) != weightsBefore) ==
           latentsArePrecisions &&
           response.workingWeightsVaryPerSweep() == latentsArePrecisions,
         "the draw moves the working weights exactly where the latents are "
         "precisions");
  expect((response.polyaGammaRows() != nullptr) ==
           (facts.latent == Augmentation::polyaGamma),
         "Polya-Gamma rows are held exactly where the row says");
}

/// The two moves some kinds have, and the parameters beside the fit.
void checkOptionalParts(const ResponseFacts& facts, ResponseModel& response,
                        const KindCheck& expect) {
  std::vector<double> fits(factsN, 0.25);
  expect(std::isfinite(response.logLikelihoodAtScaledFits(
           fits.data(), nullptr, 1.5)) == facts.scoresScaledFits,
         "the scaled fits are scored exactly where the row says");
  std::vector<double> latentsBefore = copyOf(response.latents());
  bool scaled = response.scaleLatents(1.5);
  expect(scaled == facts.rescalesLatents &&
           (copyOf(response.latents()) != latentsBefore) == scaled,
         "the latents are rescaled exactly where the row says");
  expect(response.carriesResidualDf() == facts.carriesResidualDf &&
           (response.residualDf() > 0.0) == facts.carriesResidualDf,
         "a residual df is carried exactly where the row says");
  expect(response.carriesShape() == facts.carriesShape &&
           (response.shape() > 0.0) == facts.carriesShape,
         "a shape is carried exactly where the row says");
  expect(response.carriesOrdinalThresholds() ==
             facts.carriesOrdinalThresholds &&
           (response.numOrdinalThresholds() > 0) ==
             facts.carriesOrdinalThresholds &&
           (response.ordinalThresholds() != nullptr) ==
             facts.carriesOrdinalThresholds,
         "cutpoints are carried exactly where the row says");
}

/// The per-row inputs beside the response: status, trials and weights.
void checkRowInputs(const FactsData& data, const ResponseFacts& facts,
                    const KindCheck& expect) {
  // two alike, one told that every row is censored, on equal streams
  std::vector<double> fits(factsN, 0.0);
  std::vector<double> drawn[2];
  for (int told : {0, 1}) {
    std::unique_ptr<ResponseModel> response = data.build(facts.kind, nullptr);
    if (told == 1) response->setSurvivalStatus(data.allCensored.data());
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 5u);
    response->refreshLatents(rng, fits.data(), 0.7);
    drawn[told] = copyOf(response->workingResponse());
    ext_rng_destroy(rng);
  }
  expect((drawn[0] != drawn[1]) == facts.carriesCensoring,
         "a survival status reaches the draw exactly where the row says");

  std::unique_ptr<ResponseModel> built = data.build(facts.kind, nullptr);
  std::unique_ptr<ResponseModel> withTrials =
    data.build(facts.kind, data.trials.data());
  expect(!built->setBinomialCounts(data.binary.data(), data.trials.data()) &&
           withTrials->setBinomialCounts(data.binary.data(),
                                         data.trials.data()) ==
             facts.takesTrials,
         "trials are replaced exactly on a response built with them");

  // a weight of 0 takes its row out. A multinomial row's weight is its
  // coupling's to read, so its class shows none.
  std::vector<double> weights(factsN, 1.0);
  weights[1] = 0.0;
  bool classReadsWeights = facts.weights != WeightsMeaning::none &&
                           facts.kind != ResponseKind::multinomial;
  built->setWeights(weights.data());
  expect((built->caseWeight(1) == 0.0) == classReadsWeights &&
           built->caseWeight(0) == 1.0,
         "weights are read exactly where the row gives them a meaning");
  if (classReadsWeights && facts.weights != WeightsMeaning::membership) {
    double shape = built->polyaGammaShape(0);
    weights[0] = 2.0;
    built->setWeights(weights.data());
    expect(built->caseWeight(0) == 2.0 &&
             (built->polyaGammaShape(0) == 2.0 * shape && shape > 0.0) ==
               (facts.weights == WeightsMeaning::counts),
           "a count weight is that many rows of the augmentation");
  }
}

void testRowsAgainstClasses(const FactsData& data) {
  for (const NamedKind& named : everyKind) {
    const ResponseFacts& facts = responseFacts(named.kind);
    KindCheck expect{named.name};
    std::unique_ptr<ResponseModel> response = data.build(named.kind, nullptr);
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 11u);
    expect(facts.kind == named.kind, "the row found is the kind's own");
    checkScales(facts, *response, rng, expect);
    checkAugmentation(facts, *response, rng, expect);
    checkOptionalParts(facts, *response, expect);
    checkRowInputs(data, facts, expect);
    ext_rng_destroy(rng);
  }
  printf("ok: response facts, each row against its class\n");
}

/// A finite residual df selects Student-t errors under gaussian alone.
void testKindOfRequest() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const struct {
    ResponseFamily family;
    ResponseKind kind;
  } requests[] = {{ResponseFamily::probit, ResponseKind::probit},
                  {ResponseFamily::logistic, ResponseKind::logistic},
                  {ResponseFamily::aft, ResponseKind::aft},
                  {ResponseFamily::ordinal, ResponseKind::ordinal},
                  {ResponseFamily::nbinom, ResponseKind::nbinom}};
  bool named = true;
  for (const auto& request : requests)
    for (double df : {nan, 5.0})
      named &= responseKindFor(request.family, df) == request.kind;
  for (double df : {nan, inf, -inf})
    named &= responseKindFor(ResponseFamily::gaussian, df) ==
             ResponseKind::gaussian;
  for (double df : {5.0, 0.0, -1.0})
    named &= responseKindFor(ResponseFamily::gaussian, df) ==
             ResponseKind::studentT;
  check(named, "response facts: a finite df under gaussian, and nothing else, "
               "asks for Student-t errors");
  printf("ok: response facts, the kind a request names\n");
}

/// What the factories build of each kind, written out here so that a row
/// changed alone is seen.
struct FactoryAnswers {
  ResponseFamily family;
  double residualDf;
  bool varianceForest, trials, amplitudes, singlePrecision, drawnSigma;
};

/// The rows against the factories and the chains they build.
void testRowsAgainstFactories(const FactsData& data) {
  const double none = std::numeric_limits<double>::quiet_NaN();
  const FactoryAnswers answers[] = {
    {ResponseFamily::gaussian, none, true, false, true, true, true},
    {ResponseFamily::gaussian, 5.0, false, false, false, true, true},
    {ResponseFamily::probit, none, false, false, true, false, false},
    {ResponseFamily::logistic, none, false, true, true, false, false},
    {ResponseFamily::aft, none, true, false, false, false, true},
    {ResponseFamily::ordinal, none, false, false, false, false, false},
    {ResponseFamily::nbinom, none, false, false, false, false, false}};
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 17u);
  for (const FactoryAnswers& answer : answers) {
    ResponseKind kind = responseKindFor(answer.family, answer.residualDf);
    const ResponseFacts& facts = responseFacts(kind);
    KindCheck expect{everyKind[static_cast<std::size_t>(kind)].name};
    const double* y = data.response(kind);
    SamplerOptions options;
    options.numTrees = 4;
    options.residualDf = answer.residualDf;
    options.survivalStatus = data.someCensored.data();
    options.numCategories = factsCategories;
    auto create = [&](const SamplerOptions& with) {
      return createSampler(data.x.data(), y, factsN, factsP, nullptr, nullptr,
                           answer.family, 1.0, 3.0, factsRawScale, with, &rng);
    };

    SamplerOptions variance = options;
    variance.numVarianceTrees = 2;
    expect((create(variance) != nullptr) == answer.varianceForest &&
             facts.precisionChannelFree == answer.varianceForest,
           "whether a variance forest is built");

    SamplerOptions trials = options;
    trials.trials = data.trials.data();
    expect((create(trials) != nullptr) == answer.trials &&
             facts.takesTrials == answer.trials,
           "whether trials are taken");

    SamplerOptions single = options;
    single.fp32Residual = true;
    std::unique_ptr<SamplerBase> stored = create(single);
    expect((dynamic_cast<SamplerFacade<ConstantGaussianLeaf, float>*>(
              stored.get()) != nullptr) == answer.singlePrecision &&
             facts.admitsSinglePrecision == answer.singlePrecision,
           "whether the residual is stored in single precision");

    std::unique_ptr<SamplerBase> built = create(options);
    const auto& chain =
      dynamic_cast<SamplerFacade<ConstantGaussianLeaf>&>(*built).impl().chain(
        0);
    expect(TestPeer::sigmaIsDrawn(chain) == answer.drawnSigma &&
             facts.hasResidualScale == answer.drawnSigma,
           "whether sigma is drawn");
    expect(chain.carriesUnits(0.0, 1.0) ==
               (facts.units != ResponseUnits::none) &&
             chain.carriesUnits(0.0, 0.0) ==
               (facts.units == ResponseUnits::range),
           "which transforms the chain can hold");

    expect(facts.admittedByAmplitudeCoupling == answer.amplitudes,
           "whether the row lets amplitudes combine forests");
    // the factory drops a residual df under amplitudes
    if (kind == ResponseKind::studentT) continue;
    AmplitudeSpec spec;
    spec.family = answer.family;
    spec.forests.resize(2);
    for (ForestSpec& forest : spec.forests) forest.forest.numTrees = 4;
    std::unique_ptr<SamplerBase> combined = createAmplitudeSampler(
      data.x.data(), y, factsN, factsP, nullptr, nullptr, 1.0, 3.0,
      factsRawScale, options, spec, &rng);
    expect((combined != nullptr) == answer.amplitudes,
           "whether amplitudes combine forests");
    if (combined == nullptr) continue;
    const ForestCalibration calibration = combined->forestCalibration(0, 0);
    switch (facts.latentScale) {
    case LatentScale::standardNormal:
      expect(calibration.mapAnchor == 1.0 && calibration.mapUnit == 1.0,
             "sizes are stated against a standard normal's sd");
      break;
    case LatentScale::logisticDistribution:
      // bitwise: a draw is a function of this constant's last bit
      expect(calibration.mapAnchor == std::numbers::pi / std::sqrt(3.0) &&
               calibration.mapUnit == calibration.mapAnchor,
             "sizes are stated against the logistic distribution's sd");
      break;
    case LatentScale::fromResponse:
      expect(calibration.mapAnchor > 0.0 && calibration.mapAnchor < 1.0 &&
               calibration.mapUnit ==
                 calibration.mapAnchor * calibration.responseScale,
             "sizes are stated against the response's sd");
      break;
    case LatentScale::notStated:
      expect(false, "a kind the coupling takes states its scale");
      break;
    }
  }

  MultinomialSpec spec;
  spec.numCategories = factsCategories;
  spec.counts = data.categoryCounts.data();
  spec.trials = data.categoryTrials.data();
  spec.forest.numTrees = 4;
  SamplerOptions options;
  std::unique_ptr<SamplerBase> built = createMultinomialSampler(
    data.x.data(), factsN, factsP, options, spec, &rng);
  const auto& chain =
    dynamic_cast<SamplerFacade<ConstantGaussianLeaf>&>(*built).impl().chain(0);
  const ResponseFacts& facts = responseFacts(ResponseKind::multinomial);
  KindCheck expect{"multinomial"};
  expect(!TestPeer::sigmaIsDrawn(chain) && !facts.hasResidualScale,
         "whether sigma is drawn");
  expect(!chain.carriesUnits(0.0, 1.0) && !chain.carriesUnits(0.0, 0.0) &&
           facts.units == ResponseUnits::none,
         "which transforms the chain can hold");
  ext_rng_destroy(rng);
  printf("ok: response facts, each row against the factories\n");
}

}  // namespace

void runResponseFactsTests() {
  FactsData data;
  testRowsAgainstClasses(data);
  testKindOfRequest();
  testRowsAgainstFactories(data);
}
