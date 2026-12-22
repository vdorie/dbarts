#ifndef TESTS_CPP_ENGINE_HPP
#define TESTS_CPP_ENGINE_HPP

// The samplers the engine builds, compiled once for all the component tests:
// engine.cpp holds the code of every class declared here, and a test that
// uses one links to it. A test may still instantiate the engine on a type of
// its own, a leaf model or a precision not listed, and then compiles that
// itself; a listed class it uses cannot link without engine.cpp.
//
// engine.cpp compiles every member of these classes, used or not, so a new one
// must compile for all five samplers or name the leaf models it is for in a
// requires clause.
//
// Every file must see these classes compiled alike, so a macro that changes an
// engine class is set for all of the files or for none.

#include <bartcore/bartcore.hpp>

/// Applies \p DECLARE to each leaf model and precision the factories in
/// facade.hpp build a sampler from.
#define TESTS_CPP_FOR_EACH_ENGINE(DECLARE)        \
  DECLARE(ConstantGaussianLeaf, double)           \
  DECLARE(ConstantGaussianLeaf, float)            \
  DECLARE(LinearGaussianLeaf, double)             \
  DECLARE(GPGaussianLeaf, double)                 \
  DECLARE(MonotoneConstantGaussianLeaf, double)

namespace bartcore {

#define TESTS_CPP_DECLARE_ENGINE(L, ResidT)       \
  extern template struct Forest<L, ResidT>;       \
  extern template class Chain<L, ResidT>;         \
  extern template class Sampler<L, ResidT>;       \
  extern template class SamplerFacade<L, ResidT>;
TESTS_CPP_FOR_EACH_ENGINE(TESTS_CPP_DECLARE_ENGINE)
#undef TESTS_CPP_DECLARE_ENGINE

}  // namespace bartcore

#endif  // TESTS_CPP_ENGINE_HPP
