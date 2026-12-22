// The code of the samplers engine.hpp declares, compiled here and nowhere else,
// and the fixture that runs one: a suite that uses no sampler links neither.

#include "common.hpp"

namespace bartcore {

#define TESTS_CPP_DEFINE_ENGINE(L, ResidT)        \
  template struct Forest<L, ResidT>;              \
  template class Chain<L, ResidT>;                \
  template class Sampler<L, ResidT>;              \
  template class SamplerFacade<L, ResidT>;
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
