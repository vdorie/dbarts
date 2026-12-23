// The Polya-Gamma unit draw, ext_rng_simulatePolyaGamma, on scripted uniforms:
//
// - a proposal that is not a number is drawn again.
//
// Draws come from the suite's own generators, so it neither shifts nor is
// shifted by any other suite's.

#include "assert.hpp"
#include "common.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

#include <external/random.h>

namespace {

/// A draw, and how many uniforms it read.
struct Draw {
  double value;
  std::size_t numRead;
};

/// A generator that gives listed uniforms, then a seeded stream's, and counts
/// what is read of it.
class ScriptedUniforms {
public:
  ScriptedUniforms() {
    ext_rng_userFunction uniform;
    uniform.f.stateful = &next;
    uniform.state = this;
    rng_ = ext_rng_create(EXT_RNG_ALGORITHM_USER_UNIFORM, &uniform);
  }
  ~ScriptedUniforms() { ext_rng_destroy(rng_); }
  ScriptedUniforms(const ScriptedUniforms&) = delete;
  ScriptedUniforms& operator=(const ScriptedUniforms&) = delete;

  /// What \p simulate, a function of a generator and psi, draws at \p psi from
  /// \p script and the stream after it, the same stream on every call.
  Draw draw(double (*simulate)(ext_rng*, double), double psi,
            const std::vector<double>& script) {
    script_ = &script;
    numRead_ = 0;
    stream_ = 17u;
    const double value = simulate(rng_, psi);
    return {value, numRead_};
  }

private:
  static double next(void* state) {
    ScriptedUniforms& self = *static_cast<ScriptedUniforms*>(state);
    const std::size_t i = self.numRead_++;
    if (i < self.script_->size()) return (*self.script_)[i];
    // splitmix64, which a small seed starts well
    std::uint64_t bits = self.stream_ += 0x9e3779b97f4a7c15u;
    bits = (bits ^ (bits >> 30)) * 0xbf58476d1ce4e5b9u;
    bits = (bits ^ (bits >> 27)) * 0x94d049bb133111ebu;
    return std::ldexp(static_cast<double>((bits ^ (bits >> 31)) >> 11), -53);
  }

  ext_rng* rng_;
  const std::vector<double>* script_ = nullptr;
  std::size_t numRead_ = 0;
  std::uint64_t stream_ = 0;
};

/// Two uniforms next to 1 make a normal of +Inf, and from |psi| = 3.125 its
/// proposal is NaN: the draw is that of the uniforms after it.
void testInfiniteNormal() {
  const double nearOne = 1.0 - 0x1p-32;
  // the branch, the normal's two, the reflection's, and the accepting uniform
  const std::vector<double> plain = {0.9999, 0.5, 0.5, 0.5, 0.5};
  const std::vector<double> infiniteFirst = {
    0.9999, nearOne, nearOne, 0.5, 0.5, 0.5, 0.5, 0.5};
  ScriptedUniforms uniforms;
  bool agree = true;
  for (double psi : {3.125, -7.695, 94.0, 1.28e110}) {
    const Draw expected =
      uniforms.draw(ext_rng_simulatePolyaGamma, psi, plain);
    const Draw actual =
      uniforms.draw(ext_rng_simulatePolyaGamma, psi, infiniteFirst);
    agree = agree && expected.numRead == plain.size() &&
            actual.numRead == infiniteFirst.size() &&
            actual.value == expected.value;
  }
  check(agree, "a proposal from an infinite normal is drawn again");
  printf("ok: a proposal that is not a number\n");
}

}  // namespace

void runPgunitTests() { testInfiniteNormal(); }
