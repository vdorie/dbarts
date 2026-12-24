// The code of the samplers engine.hpp declares, compiled here and nowhere else,
// and the fixtures that make one: a suite that uses no sampler links neither.

#include "common.hpp"

namespace bartcore {

#define TESTS_CPP_DEFINE_ENGINE(L, ResidT)        \
  template struct Forest<L, ResidT>;              \
  template class Chain<L, ResidT>;                \
  template class Sampler<L, ResidT>;
TESTS_CPP_FOR_EACH_ENGINE(TESTS_CPP_DEFINE_ENGINE)

}  // namespace bartcore

// A burned-in sampler for mutation tests: strong signal in both columns so
// trees certainly split.
std::unique_ptr<ConstantLeafSampler> makeBurnedInSampler(
  std::vector<double>& x, std::vector<double>& y, size_t n, ext_rng* rng) {
  SamplerOptions options;
  options.numTrees = 25;
  auto sampler = std::make_unique<ConstantLeafSampler>(
    x.data(), y.data(), n, size_t(2), nullptr, nullptr, ResponseFamily::gaussian, 1.0, 3.0,
    0.37804942330213542, options, &rng);
  Results empty;
  sampler->run(100, 0, empty);
  return sampler;
}

std::unique_ptr<SamplerBase> CreationFixture::create(
    CreationRoute route, const double* x, const SamplerOptions& options,
    ext_rng* const* rngs) const {
  const double sigma = 1.0, df = 3.0, rawScale = 0.37804942330213542;
  switch (route) {
    case CreationRoute::ingesting:
      return createSampler(x, y.data(), n, p, nullptr, nullptr, family, sigma,
                           df, rawScale, options, rngs);
    case CreationRoute::overStore: {
      ColumnStore store;
      store.sparseDensityCutoff = options.sparseDensityThreshold;
      if (!store.build(creationPredictorSource(options.predictors, x, n, p),
                       nullptr, options.maxNumCuts, options.useQuantiles,
                       options.leafCovariateColumns, options.numLeafCovariates))
        return nullptr;
      SamplerOptions rest = options;
      rest.predictors = {};
      return createSamplerOverStore(std::move(store), y.data(), nullptr,
                                    nullptr, family, sigma, df, rawScale, rest,
                                    rngs);
    }
    case CreationRoute::amplitude: {
      AmplitudeSpec spec;
      spec.family = family;
      spec.forests.resize(2);
      spec.forests[0].forest.numTrees = 6;
      spec.forests[1].forest.numTrees = 4;
      spec.forests[1].kind = ForestKind::numeric;
      spec.forests[1].basis = basis.data();
      return createAmplitudeSampler(x, y.data(), n, p, nullptr, nullptr, sigma,
                                    df, rawScale, options, spec, rngs);
    }
    case CreationRoute::multinomial: {
      MultinomialSpec spec;
      spec.numCategories = numCategories;
      spec.counts = counts.data();
      spec.trials = trials.data();
      spec.forest.numTrees = 6;
      return createMultinomialSampler(x, n, p, options, spec, rngs);
    }
  }
  return nullptr;
}
