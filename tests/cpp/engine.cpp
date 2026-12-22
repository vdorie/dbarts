// The code of the samplers engine.hpp declares, compiled here and nowhere else.

#include "engine.hpp"

namespace bartcore {

#define TESTS_CPP_DEFINE_ENGINE(L, ResidT)        \
  template struct Forest<L, ResidT>;              \
  template class Chain<L, ResidT>;                \
  template class Sampler<L, ResidT>;              \
  template class SamplerFacade<L, ResidT>;
TESTS_CPP_FOR_EACH_ENGINE(TESTS_CPP_DEFINE_ENGINE)

}  // namespace bartcore
