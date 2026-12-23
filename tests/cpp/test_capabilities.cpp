// The capability object of every kind of sampler the engine builds: which
// facets it holds, that each is present exactly where the engine's own
// functions, called on the Sampler itself, take the call, and that a facet's
// functions do what the Sampler's do.

#include "common.hpp"

#include <functional>
#include <string>

namespace {

/// A bit for each facet, so that one fixture's answer is one number.
enum FacetBit : unsigned {
  residualScale = 1u << 0,
  censoring = 1u << 1,
  residualDf = 1u << 2,
  shapeParameter = 1u << 3,
  binomialCounts = 1u << 4,
  varianceForest = 1u << 5,
  amplitudeCoupling = 1u << 6,
  countsCoupling = 1u << 7,
  additiveLocation = 1u << 8,
  lengthscales = 1u << 9
};

template <bool IsConst>
unsigned facetBits(const BasicSamplerCapabilities<IsConst>& has) {
  unsigned bits = 0;
  auto add = [&](const auto* facet, FacetBit bit) {
    if (facet != nullptr) bits |= bit;
  };
  add(has.residualScale, residualScale);
  add(has.censoring, censoring);
  add(has.residualDf, residualDf);
  add(has.shape, shapeParameter);
  add(has.binomialCounts, binomialCounts);
  add(has.varianceForest, varianceForest);
  add(has.amplitudeCoupling, amplitudeCoupling);
  add(has.countsCoupling, countsCoupling);
  add(has.additiveLocation, additiveLocation);
  add(has.lengthscales, lengthscales);
  return bits;
}

/// Data for the fixtures, and what the setters install into them.
struct CapabilityData {
  static constexpr std::size_t n = 80, p = 2, numTest = 7, K = 3,
                               numChains = 2;

  std::vector<double> x, xTest, y, binary, counts, category, status, status2,
    successes, trials, successes2, trials2, basis, column, weights,
    categoryOffset, categoryTestOffset;
  std::vector<int> table, tableTrials, table2;
  std::vector<ext_rng*> rngs;

  CapabilityData() {
    ext_rng* rng = generator(8300u);
    for (std::size_t i = 0; i < n * p; ++i)
      x.push_back(ext_rng_simulateContinuousUniform(rng));
    for (std::size_t i = 0; i < numTest * p; ++i)
      xTest.push_back(ext_rng_simulateContinuousUniform(rng));
    table.assign(n * K, 0);
    table2.assign(n * K, 0);
    tableTrials.assign(n, 1);
    for (std::size_t i = 0; i < n; ++i) {
      y.push_back(2.0 * x[i] - x[i + n] +
                  0.3 * (ext_rng_simulateContinuousUniform(rng) - 0.5));
      binary.push_back(y[i] > 0.5 ? 1.0 : 0.0);
      counts.push_back(static_cast<double>(i % 4));
      category.push_back(static_cast<double>(1 + i % K));
      status.push_back(i % 5 == 0 ? 0.0 : 1.0);
      status2.push_back(i % 3 == 0 ? 0.0 : 1.0);
      trials.push_back(static_cast<double>(1 + i % 5));
      successes.push_back(binary[i] * trials[i]);
      trials2.push_back(static_cast<double>(4 + i % 3));
      successes2.push_back(trials2[i]);
      basis.push_back(1.0);
      basis.push_back(x[i] > 0.5 ? 1.0 : 0.0);
      column.push_back(1.0 + 3.0 * x[i + n]);
      weights.push_back(1.0 + static_cast<double>(i % 3));
      table[(i % K) * n + i] = 1;
      table2[i] = 1;
    }
    for (std::size_t i = 0; i < n * K; ++i)
      categoryOffset.push_back(i < n ? 1.5 : 0.0);
    for (std::size_t i = 0; i < numTest * K; ++i)
      categoryTestOffset.push_back(i < numTest ? 1.5 : 0.0);
  }
  CapabilityData(const CapabilityData&) = delete;
  CapabilityData& operator=(const CapabilityData&) = delete;
  ~CapabilityData() {
    for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  }

  ext_rng* generator(std::uint32_t seed) {
    rngs.push_back(
      ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr));
    ext_rng_setSeed(rngs.back(), seed);
    return rngs.back();
  }
  /// A generator for each chain, seeded alike at every call, so that two
  /// samplers built alike draw alike.
  ext_rng* const* generators() {
    for (std::size_t c = 0; c < numChains; ++c)
      generator(8310u + static_cast<std::uint32_t>(c));
    return rngs.data() + rngs.size() - numChains;
  }

  static SamplerOptions options() {
    SamplerOptions options;
    options.numTrees = 5;
    options.numChains = numChains;
    return options;
  }

  template <typename L = ConstantGaussianLeaf>
  std::unique_ptr<Sampler<L>> single(const std::vector<double>& response,
                                     ResponseFamily family,
                                     const SamplerOptions& options) {
    auto sampler = std::make_unique<Sampler<L>>(
      x.data(), response.data(), n, p, nullptr, nullptr, family, 1.0, 3.0,
      0.37804942330213542, options, generators());
    sampler->setTestPredictors(xTest.data(), numTest);
    return sampler;
  }

  /// Two forests, the first on one numeric column whose scale its default sd
  /// is taken from, the second on two levels; amplitudes 1 and 2 wide.
  std::unique_ptr<Sampler<ConstantGaussianLeaf>> amplitudes() {
    AmplitudeSpec spec;
    spec.forests.resize(2);
    spec.forests[0].forest.numTrees = 5;
    spec.forests[0].kind = ForestKind::numeric;
    spec.forests[0].basis = weights.data();
    spec.forests[1].forest.numTrees = 4;
    spec.forests[1].kind = ForestKind::levels;
    spec.forests[1].basis = basis.data();
    spec.forests[1].numBasisColumns = 2;
    return std::make_unique<Sampler<ConstantGaussianLeaf>>(
      x.data(), y.data(), n, p, nullptr, nullptr, 1.0, 3.0,
      0.37804942330213542, options(), spec, generators());
  }

  std::unique_ptr<Sampler<ConstantGaussianLeaf>> multinomial() {
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = table.data();
    spec.trials = tableTrials.data();
    spec.forest.numTrees = 4;
    auto sampler = std::make_unique<Sampler<ConstantGaussianLeaf>>(
      x.data(), n, p, options(), spec, generators());
    sampler->setTestPredictors(xTest.data(), numTest);
    return sampler;
  }
};

/// What three sweeps from here record, and the state they leave.
struct Behavior {
  std::vector<double> sigma, trainingFits, testFits;
  SamplerStateData state;
};

Behavior behaviorOf(SamplerBase& sampler) {
  constexpr std::size_t numSweeps = 3;
  const SamplerShape shape = sampler.shape();
  const std::size_t numDraws =
    numSweeps * shape.numChains * shape.numReportedLocations;
  Behavior seen;
  seen.sigma.assign(numSweeps * shape.numChains, 0.0);
  seen.trainingFits.assign(numDraws * shape.numObservations, 0.0);
  if (shape.testFitsAreDefined)
    seen.testFits.assign(numDraws * shape.numTestObservations, 0.0);
  Results results;
  results.numReportedLocations = shape.numReportedLocations;
  results.sigma = seen.sigma.data();
  results.trainingFits = seen.trainingFits.data();
  if (!seen.testFits.empty()) results.testFits = seen.testFits.data();
  sampler.run(0, numSweeps, results);
  sampler.getState(seen.state);
  return seen;
}

bool sameBehavior(const Behavior& a, const Behavior& b) {
  return sameBits(a.sigma, b.sigma) &&
         sameBits(a.trainingFits, b.trainingFits) &&
         sameBits(a.testFits, b.testFits) && statesIdentical(a.state, b.state);
}

/// One kind of sampler, made anew by \p build and alike at every call.
template <typename L>
struct CapabilityCase {
  std::string name;
  std::function<std::unique_ptr<Sampler<L>>()> build;
  unsigned expected;

  void expect(bool passed, const std::string& what) const {
    check(passed, ("capabilities (" + name + "): " + what).c_str());
  }

  /// A setter: \p write calls it on whatever it is handed, a facet or the
  /// Sampler. The Sampler's own takes the call, by its answer or, answering
  /// nothing, by a change in what is drawn, exactly where the facet is; a
  /// refusal changes nothing; and the facet's does as the Sampler's.
  template <typename Facet, typename Write>
  void checkSetter(const char* function, Facet* SamplerCapabilities::*facet,
                   Write write) const {
    auto untouched = build(), direct = build(), through = build();
    Facet* held = through->capabilities().*facet;
    const bool present = held != nullptr;
    constexpr bool answers = !std::is_void_v<decltype(write(*direct))>;
    if constexpr (answers)
      expect(write(*direct) == present,
             std::string(function) + " is taken exactly where its facet is");
    else
      write(*direct);
    const Behavior ofDirect = behaviorOf(*direct);
    expect(sameBehavior(ofDirect, behaviorOf(*untouched)) != present,
           std::string(function) + " acts exactly where its facet is");
    if (!present) return;
    if constexpr (answers)
      expect(write(*held), std::string(function) + " is taken by the facet");
    else
      write(*held);
    expect(sameBehavior(behaviorOf(*through), ofDirect),
           std::string(function) + " acts through the facet as directly");
  }

  /// A read of \p size doubles, \p read answering whether there was one: the
  /// Sampler's own answers exactly where the facet is, and the facet's gives
  /// the same values.
  template <typename Facet, typename Read>
  void checkRead(const char* function, Facet* SamplerCapabilities::*facet,
                 std::size_t size, Read read) const {
    auto sampler = build();
    behaviorOf(*sampler);
    Facet* held = sampler->capabilities().*facet;
    std::vector<double> direct(size, -1.0), through(size, -2.0);
    expect(read(*sampler, direct.data()) == (held != nullptr),
           std::string(function) + " answers exactly where its facet is");
    if (held == nullptr) return;
    expect(read(*held, through.data()) && sameBits(direct, through),
           std::string(function) + " reads through the facet as directly");
  }

  void checkPresence() const {
    auto sampler = build();
    const Sampler<L>& reader = *sampler;
    const SamplerCapabilities has = sampler->capabilities();
    const ConstSamplerCapabilities reads = reader.capabilities();
    expect(facetBits(has) == expected, "the facets it holds");
    expect(facetBits(reads) == expected && has.shape == reads.shape &&
             has.amplitudeCoupling == reads.amplitudeCoupling,
           "a const sampler holds the same ones");
    const bool coupled = has.amplitudeCoupling != nullptr;
    expect(sampler->chain(0).supportsForestWeights() == coupled &&
             sampler->chain(0).forestReportingIsDefined() == coupled &&
             (reader.shape().numAmplitudes > 0) == coupled,
           "the coupling's three answers about its amplitudes are one");
    behaviorOf(*sampler);
    expect(facetBits(sampler->capabilities()) == expected,
           "the same after sweeps");
  }

  void checkParameters(const CapabilityData& data) const {
    using Has = SamplerCapabilities;
    checkSetter("setSigma", &Has::residualScale,
                [](auto& target) { target.setSigma(2.5); });
    checkSetter("setSurvivalStatus", &Has::censoring, [&](auto& target) {
      target.setSurvivalStatus(data.status2.data());
    });
    checkSetter("setResidualDf", &Has::residualDf,
                [](auto& target) { return target.setResidualDf(30.0); });
    checkSetter("setNegativeBinomialShape", &Has::shape, [](auto& target) {
      return target.setNegativeBinomialShape(5.0);
    });
    checkRead("shapeParameter", &Has::shape, 1,
              [](const auto& target, double* out) {
                *out = target.shapeParameter(1);
                return *out > 0.0;
              });
    checkSetter("setBinomialCounts", &Has::binomialCounts, [&](auto& target) {
      return target.setBinomialCounts(data.successes2.data(),
                                      data.trials2.data());
    });
    checkSetter("setLeafLengthscales", &Has::lengthscales, [](auto& target) {
      const double lengthscale = 0.4;
      bool held = false;
      return target.setLeafLengthscales(&lengthscale, 1, &held);
    });
  }

  void checkCouplings(const CapabilityData& data) const {
    using Has = SamplerCapabilities;
    checkRead("amplitudes", &Has::amplitudeCoupling, 3,
              [](const auto& target, double* out) {
                return target.amplitudes(1, out);
              });
    checkSetter("setForestBasis", &Has::amplitudeCoupling, [&](auto& target) {
      return target.setForestBasis(0, data.column.data(), 1);
    });
    checkSetter("setForestBasisRescaled", &Has::amplitudeCoupling,
                [&](auto& target) {
                  return target.setForestBasisRescaled(
                           0, data.column.data(), 1) ==
                         BasisRescaleResult::rescaled;
                });
    checkSetter("setForestWeights", &Has::amplitudeCoupling, [&](auto& target) {
      return target.setForestWeights(1, data.weights.data());
    });
    checkSetter("setForestMapSd", &Has::amplitudeCoupling,
                [](auto& target) { return target.setForestMapSd(1, 0.1); });
    checkSetter("setForestCoefficientPrior", &Has::amplitudeCoupling,
                [](auto& target) {
                  return target.setForestCoefficientPrior(1, true, NAN, NAN);
                });
    checkSetter("setCounts", &Has::countsCoupling, [&](auto& target) {
      return target.setCounts(data.table2.data(), data.tableTrials.data());
    });
    checkSetter("setCategoryOffset", &Has::countsCoupling, [&](auto& target) {
      return target.setCategoryOffset(data.categoryOffset.data());
    });
    checkSetter("setCategoryTestOffset", &Has::countsCoupling,
                [&](auto& target) {
                  return target.setCategoryTestOffset(
                    data.categoryTestOffset.data());
                });
  }

  /// predictVariance and predictPerForest answer nothing, so they are held to
  /// the facet alone.
  void checkFits(const CapabilityData& data) const {
    using Has = SamplerCapabilities;
    const std::size_t n = CapabilityData::n, numTest = CapabilityData::numTest;
    checkRead("fitsWithoutOffset", &Has::additiveLocation, n,
              [](auto& target, double* out) {
                return target.fitsWithoutOffset(1, out);
              });
    checkRead("currentVarianceFits", &Has::varianceForest, n,
              [](auto& target, double* out) {
                return target.currentVarianceFits(1, false, out);
              });
    const PredictorSource source =
      densePredictorSource(data.xTest.data(), numTest, CapabilityData::p);
    if ((expected & varianceForest) != 0)
      checkRead("predictVariance", &Has::varianceForest,
                numTest * 2 * CapabilityData::numChains,
                [&](auto& target, double* out) {
                  target.predictVariance(source, numTest, 1, out);
                  return out[0] > 0.0;
                });
    if ((expected & amplitudeCoupling) != 0)
      checkRead("predictPerForest", &Has::amplitudeCoupling,
                numTest * 2 * CapabilityData::numChains,
                [&](auto& target, double* out) {
                  target.predictPerForest(source, numTest, 1, out);
                  return true;
                });
  }

  void run(const CapabilityData& data) const {
    checkPresence();
    checkParameters(data);
    checkCouplings(data);
    checkFits(data);
  }
};

/// The single-forest constant-leaf kinds: one family each, and the options
/// that select a kind or a facet within one.
void testFamilies(CapabilityData& data) {
  auto run = [&](const char* name, const std::vector<double>& response,
                 ResponseFamily family, const SamplerOptions& options,
                 unsigned expected) {
    CapabilityCase<ConstantGaussianLeaf>{
      name, [&] { return data.single(response, family, options); },
      expected | additiveLocation}.run(data);
  };
  using enum ResponseFamily;
  const SamplerOptions plain = CapabilityData::options();
  run("gaussian", data.y, gaussian, plain, residualScale);
  run("probit", data.binary, probit, plain, 0);
  run("logistic", data.binary, logistic, plain, 0);
  SamplerOptions options = plain;
  options.trials = data.trials.data();
  run("binomial", data.successes, logistic, options, binomialCounts);
  options = plain;
  options.residualDf = 5.0;
  run("student-t", data.y, gaussian, options, residualScale | residualDf);
  options = plain;
  options.survivalStatus = data.status.data();
  run("aft", data.y, aft, options, residualScale | censoring);
  options = plain;
  options.numCategories = CapabilityData::K;
  run("ordinal", data.category, ordinal, options, 0);
  options = plain;
  options.shape = 2.0;
  run("nbinom", data.counts, nbinom, options, shapeParameter);
  options = plain;
  options.numVarianceTrees = 4;
  options.keepTrees = true;
  options.numSamplesToStore = 2;
  run("variance forest", data.y, gaussian, options, varianceForest);
  printf("ok: capabilities, the response families\n");
}

void testCouplings(CapabilityData& data) {
  CapabilityCase<ConstantGaussianLeaf>{
    "amplitudes", [&] { return data.amplitudes(); },
    residualScale | amplitudeCoupling | additiveLocation}.run(data);
  CapabilityCase<ConstantGaussianLeaf>{
    "multinomial", [&] { return data.multinomial(); },
    countsCoupling}.run(data);
  printf("ok: capabilities, the forest couplings\n");
}

void testLeaves(CapabilityData& data) {
  const std::size_t covariate = 1;
  SamplerOptions options = CapabilityData::options();
  options.leafCovariateColumns = &covariate;
  options.numLeafCovariates = 1;
  CapabilityCase<LinearGaussianLeaf>{
    "linear leaf", [&] {
      return data.single<LinearGaussianLeaf>(data.y, ResponseFamily::gaussian,
                                             options);
    }, residualScale | additiveLocation}.run(data);
  options.gpLeaves = true;
  CapabilityCase<GPGaussianLeaf>{
    "gp leaf", [&] {
      return data.single<GPGaussianLeaf>(data.y, ResponseFamily::gaussian,
                                         options);
    }, residualScale | additiveLocation | lengthscales}.run(data);
  const std::int8_t directions[] = {1, 0};
  options = CapabilityData::options();
  options.monotoneDirections = directions;
  CapabilityCase<MonotoneConstantGaussianLeaf>{
    "monotone leaf", [&] {
      return data.single<MonotoneConstantGaussianLeaf>(
        data.y, ResponseFamily::gaussian, options);
    }, residualScale | additiveLocation}.run(data);
  printf("ok: capabilities, the leaf models\n");
}

}  // namespace

void runCapabilitiesTests() {
  CapabilityData data;
  testFamilies(data);
  testCouplings(data);
  testLeaves(data);
}
