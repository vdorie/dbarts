// The Polya-Gamma unit draw, ext_rng_simulatePolyaGamma, which settles its two
// comparisons by cheap bounds where it can, against the same draw without them:
//
// - the bounds on the tail's probability (external/polyaGammaTail.h);
// - on scripted uniforms, the same value from the same number of uniforms with
//   the first or the accepting uniform on either side of every bound;
// - a proposal that is not a number is drawn again;
// - the same values over a long run.
//
// Draws come from the suite's own generators, so it neither shifts nor is
// shifted by any other suite's.

#include "assert.hpp"
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

#include <external/nmath.h>
#include <external/random.h>

#include <external/polyaGammaTail.h>

namespace {

// Whether the library's C and this file are known to round alike: on macOS with
// clang, which compiles both, and fuses a product with a sum within one
// expression in both. Elsewhere this file cannot see how the C was built. Its
// compiler may be another, for another processor by default (Ubuntu's amd64v3
// GCC fuses, clang beside it does not), and GCC fuses across statements unless
// told not to, as the Makefile's -ffp-contract=on tells it here. The tail's
// probability and a draw then differ in their last digits.
#if defined(__APPLE__) && defined(__clang__)
constexpr bool kRoundsAlike = true;
#else
constexpr bool kRoundsAlike = false;
#endif

constexpr double kTruncationPoint = 0.64;

/// The nth coefficient of the draw's alternating series.
double referenceSeriesCoefficient(std::size_t n, double x) {
  const double nPlusHalf = static_cast<double>(n) + 0.5;
  return x <= kTruncationPoint
           ? M_PI * nPlusHalf * std::pow(2.0 / (M_PI * x), 1.5) *
               std::exp(-2.0 * nPlusHalf * nPlusHalf / x)
           : M_PI * nPlusHalf *
               std::exp(-0.5 * nPlusHalf * nPlusHalf * M_PI * M_PI * x);
}

/// The probability that the proposal comes from the exponential tail.
double referenceTailProbability(double z) {
  const double t = kTruncationPoint;
  const double rate = 0.125 * M_PI * M_PI + 0.5 * z * z;
  const double b = std::sqrt(1.0 / t) * (t * z - 1.0);
  const double a = -std::sqrt(1.0 / t) * (t * z + 1.0);
  const double logMass = std::log(rate) + rate * t;
  const double logTailB = logMass - z + ext_pnorm(b, 0.0, 1.0, 1, 1);
  const double logTailA = logMass + z + ext_pnorm(a, 0.0, 1.0, 1, 1);
  const double headToTailRatio =
    (4.0 / M_PI) * (std::exp(logTailB) + std::exp(logTailA));
  return 1.0 / (1.0 + headToTailRatio);
}

/// An inverse-Gaussian(1 / z, 1) draw truncated to (0, kTruncationPoint].
double referenceTruncatedInverseGaussian(ext_rng* rng, double z) {
  const double t = kTruncationPoint;
  double result;
  if (z < 1.0 / t) {
    do {
      double e1, e2;
      do {
        e1 = ext_rng_simulateExponential(rng, 1.0);
        e2 = ext_rng_simulateExponential(rng, 1.0);
      } while (e1 * e1 > 2.0 * e2 / t);
      result = t / ((1.0 + t * e1) * (1.0 + t * e1));
    } while (ext_rng_simulateContinuousUniform(rng) >
             std::exp(-0.5 * z * z * result));
  } else {
    const double mean = 1.0 / z;
    do {
      double y = ext_rng_simulateStandardNormal(rng);
      y *= y;
      const double meanY = mean * y;
      result = mean + 0.5 * mean * meanY -
               0.5 * mean * std::sqrt(4.0 * meanY + meanY * meanY);
      if (ext_rng_simulateContinuousUniform(rng) > mean / (mean + result))
        result = mean * mean / result;
    } while (!(result > 0.0 && result <= t));
  }
  return result;
}

/// The unit draw with the tail's probability and the series always formed, for
/// |psi| to 1e154.
double referencePolyaGamma(ext_rng* rng, double psi) {
  const double z = 0.5 * std::fabs(psi);
  const double rate = 0.125 * M_PI * M_PI + 0.5 * z * z;
  const double tailProbability = referenceTailProbability(z);
  for (;;) {
    const double x =
      ext_rng_simulateContinuousUniform(rng) < tailProbability
        ? kTruncationPoint + ext_rng_simulateExponential(rng, 1.0) / rate
        : referenceTruncatedInverseGaussian(rng, z);
    double bound = referenceSeriesCoefficient(0, x);
    const double u = ext_rng_simulateContinuousUniform(rng) * bound;
    for (std::size_t n = 1;; ++n) {
      if (n % 2 == 1) {
        bound -= referenceSeriesCoefficient(n, x);
        if (u <= bound) return 0.25 * x;
      } else {
        bound += referenceSeriesCoefficient(n, x);
        if (u > bound) break;
      }
    }
  }
}

/// Whether two draws are the same, to the bit where the two sides round alike.
/// Draws that took another branch or proposal are further apart than 1e-10.
bool sameValue(double actual, double expected) {
  return actual == expected ||
         (!kRoundsAlike &&
          std::fabs(actual - expected) <= 1e-10 * std::fabs(expected));
}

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

/// Whether the library's draw and the reference agree at \p psi on \p script,
/// in their values and in the uniforms they read. \p numRead, where given,
/// gets how many the reference read.
bool agreeOn(ScriptedUniforms& uniforms, double psi,
             const std::vector<double>& script,
             std::size_t* numRead = nullptr) {
  const Draw expected = uniforms.draw(referencePolyaGamma, psi, script);
  const Draw actual = uniforms.draw(ext_rng_simulatePolyaGamma, psi, script);
  if (numRead != nullptr) *numRead = expected.numRead;
  return sameValue(actual.value, expected.value) &&
         actual.numRead == expected.numRead;
}

/// \p u and the doubles on either side of it; where the two sides may round
/// apart, points just far enough from it that both see them alike.
std::vector<double> around(double u) {
  if (!kRoundsAlike) return {u - 1e-12, u + 1e-12};
  return {std::nextafter(u, -1.0), u, std::nextafter(u, 2.0)};
}

/// The uniform the exponential draw turns into \p e, above 0, reading no other.
double uniformForExponential(double e) {
  const double doublings = std::floor(e / M_LN2);
  return std::ldexp(1.0 + (e - doublings * M_LN2),
                    -static_cast<int>(doublings) - 1);
}

/// The two bounds on the tail's probability: the polynomial's gap on [0, 4] at
/// a fifth of its margin, where between two of the points it grows by less than
/// 1e-9, and the bound from 4 on at 4, the probability falling.
void testTailBounds() {
  const int numPoints = 100001;
  double largestGap = 0.0, last = 1.0;
  bool falls = true;
  for (int i = 0; i < numPoints; ++i) {
    const double z = std::sqrt(16.0 * i / (numPoints - 1));
    const double p = pgTailProbability(z);
    largestGap = std::max(largestGap, std::fabs(pgTailApproximation(z) - p));
    falls = falls && p < last;
    last = p;
  }
  check(largestGap <= 2e-7 && 5.0 * largestGap <= pgTailMargin,
        "the tail probability's polynomial is within a fifth of its margin");
  check(falls && last < pgTailBound,
        "the tail probability falls to below its bound at z = 4");
  printf("ok: the tail probability's bounds (largest gap %.4g)\n", largestGap);
}

/// The first uniform about p, the polynomial's margin and the bound past z = 4,
/// at z on a grid and beside each z where the draw changes form.
void testBranchUniform() {
  std::vector<double> zs;
  for (int i = 0; i <= 2000; ++i) zs.push_back(i / 500.0);
  for (int i = 1; i <= 224; ++i) zs.push_back(4.0 + 0.25 * i);
  for (double z : {4.0, 1.5625}) {
    zs.push_back(std::nextafter(z, 0.0));
    zs.push_back(z);
    zs.push_back(std::nextafter(z, 5.0));
  }

  ScriptedUniforms uniforms;
  int numApart = 0;
  for (double z : zs) {
    const double p = referenceTailProbability(z);
    std::vector<double> firsts = around(p);
    for (double u : around(0.0127)) firsts.push_back(u);
    for (double gap : {5e-7, 9e-7, 1.1e-6, 2e-6}) {
      firsts.push_back(p - gap);
      firsts.push_back(p + gap);
    }
    for (double u : firsts)
      if (!agreeOn(uniforms, 2.0 * z, {u})) ++numApart;
  }
  check(numApart == 0, "the branch uniform decides as the tail probability");
  printf("ok: the branch uniform at its bounds\n");
}

/// The accepting uniform about 0.99 and about the lowest that a proposal can
/// reject, on proposals of every size. The second term is largest against the
/// first at the truncation point, so proposals sit just either side of it.
void testAcceptingUniform() {
  struct Proposal {
    double psi;
    std::vector<double> script; // up to the accepting uniform
  };
  std::vector<Proposal> proposals;
  // from the tail, past the truncation point; the last makes a subnormal first
  // term
  for (double e : {1e-15, 0.01, 1.0, 5.0, 40.0, 742.0})
    proposals.push_back({0.0, {0.1, uniformForExponential(e)}});
  // up to it, from two exponentials and a thinning uniform
  for (double e : {1e-15, 0.5, 4.0, 10.0})
    proposals.push_back({0.0,
                         {0.9, uniformForExponential(e),
                          uniformForExponential(e * e + 1.0), 0.5}});
  // and from a normal near 0, at about 2 / |psi|; the last two make a
  // subnormal first term and one that is 0
  for (double psi : {3.125, 20.0, 2000.0, 2900.0, 1e6})
    proposals.push_back({psi, {0.9999, 0.5, 0.5, 0.5}});

  std::vector<double> accepting = {0.5, std::nextafter(0.99, 0.0), 0.99,
                                   std::nextafter(0.99, 1.0),
                                   std::nextafter(1.0, 0.0)};
  for (int i = 0; i <= 100; ++i) accepting.push_back(0.994 + 1e-5 * i);

  ScriptedUniforms uniforms;
  int numApart = 0, numRejected = 0;
  bool scriptsHold = true;
  for (const Proposal& proposal : proposals) {
    std::vector<double> script = proposal.script;
    script.push_back(0.0);
    for (double u : accepting) {
      script.back() = u;
      std::size_t numRead;
      if (!agreeOn(uniforms, proposal.psi, script, &numRead)) ++numApart;
      if (numRead > script.size()) ++numRejected;
      // a half accepts any proposal, so the draw ends where the script does
      if (u == 0.5) scriptsHold = scriptsHold && numRead == script.size();
    }
  }
  check(scriptsHold, "each script gives its proposal and accepting uniform");
  check(numRejected > 0, "some accepting uniform rejects its proposal");
  check(numApart == 0, "the accepting uniform decides as the series");
  printf("ok: the accepting uniform at its bound (%d rejected)\n", numRejected);
}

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

/// Plain draws, |psi| uniform to 24 and every thousandth a power of ten to
/// 1e153, of both signs. A uniform seldom falls near a bound here: the scripted
/// draws are what tests those.
void testLongRun() {
  const int numDraws = 1000000;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* referenceRng =
    ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* psiRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 29);
  ext_rng_setSeed(referenceRng, 29);
  ext_rng_setSeed(psiRng, 31);
  int numApart = 0;
  for (int i = 0; i < numDraws; ++i) {
    const double absPsi = i % 1000 == 0
                            ? std::pow(10.0, i / 1000 % 154)
                            : 24.0 * ext_rng_simulateContinuousUniform(psiRng);
    const bool negative = ext_rng_simulateContinuousUniform(psiRng) < 0.5;
    const double psi = negative ? -absPsi : absPsi;
    if (!sameValue(ext_rng_simulatePolyaGamma(rng, psi),
                   referencePolyaGamma(referenceRng, psi)))
      ++numApart;
  }
  check(numApart == 0, "a long run draws what the reference draws");
  check(rngStreamsAgree(rng, referenceRng),
        "a long run reads the uniforms the reference reads");
  ext_rng_destroy(psiRng);
  ext_rng_destroy(referenceRng);
  ext_rng_destroy(rng);
  printf("ok: a long run of the unit draw\n");
}

}  // namespace

void runPgunitTests() {
  testTailBounds();
  testBranchUniform();
  testAcceptingUniform();
  testInfiniteNormal();
  testLongRun();
}
