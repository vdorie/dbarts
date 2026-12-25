// The Polya-Gamma unit draw, ext_rng_simulatePolyaGamma:
//
// - its distribution function against PG(1, psi)'s own, made another way, on
//   both sides of |psi| 3.125, where the proposal changes;
// - the bounds on the tail's probability (external/polyaGammaTail.h).
//
// The rest is against the same draw without the bounds that settle its three
// comparisons, which on scripted uniforms sees what no run of draws could:
//
// - the same value from the same number of uniforms with the first, a head
//   proposal's or the accepting uniform on either side of every bound;
// - a refused proposal goes back to the choice between head and tail;
// - which proposal is made on either side of |psi| 3.125;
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
#include <cstdio>
#include <iterator>
#include <limits>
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
/// The least and the proposal's rate of a normal whose inverse square is up to
/// the truncation point.
constexpr double kNormalBound = 1.25;
constexpr double kNormalRate = 1.8042472;

/// The k / 100 quantiles of PG(1, psi), k = 1 to 99.
struct UnitQuantiles {
  double psi;
  double q[99];
};

#include "pgunit_refs.inc"

/// The two uniforms of a normal of 0: the middle of a layer the ziggurat takes
/// at once.
constexpr double kZeroNormalFirst = 0x1p-33;
constexpr double kZeroNormalSecond = 2.5 * 0x1p-32;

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
    double v;
    do {
      const double n =
        kNormalBound + ext_rng_simulateExponential(rng, 1.0) / kNormalRate;
      const double d = n - kNormalRate;
      result = 1.0 / (n * n);
      v = 0.5 * (d * d + z * z * result);
    } while (ext_rng_simulateContinuousUniform(rng) > std::exp(-v));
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

/// The unit draw with the tail's probability, a head proposal's exp and the
/// series always formed, for |psi| to 1e154.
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

/// Whether the library's draw and the reference agree at \p psi on \p script,
/// in their values and in the uniforms they read. \p numRead, where given,
/// gets how many the reference read.
bool agreeOn(ScriptedUniforms& uniforms, double psi,
             const std::vector<double>& script,
             std::size_t* numRead = nullptr) {
  const ScriptedDraw expected = uniforms.draw(referencePolyaGamma, psi, script);
  const ScriptedDraw actual =
    uniforms.draw(ext_rng_simulatePolyaGamma, psi, script);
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

/// The uniform the exponential draw turns into \p e.
double uniformForExponential(double e) { return std::exp(-e); }

/// The chance that the draw accepts a proposal \p x: its series over the
/// series' first term. Twenty terms are past a double's digits at every x.
double acceptanceProbability(double x) {
  double sum = 0.0;
  for (std::size_t n = 20; n-- > 0;)
    sum = referenceSeriesCoefficient(n, x) - sum;
  return sum / referenceSeriesCoefficient(0, x);
}

/// Plain draws in 100 cells of equal probability under PG(1, psi), by a
/// chi-square test and by the largest gap between the two distribution
/// functions at the cells' edges. Seen nine times in ten at this many draws: a
/// gap of 0.0014, or one cell's share wrong by a twentieth of itself. Smaller
/// errors, a refusal left out among them, are the scripted draws' to see.
void testDistribution() {
  const int numDraws = 4000000;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 41);
  double leastP = 1.0, largestGap = 0.0;
  for (const UnitQuantiles& cell : kUnitQuantiles) {
    std::vector<double> counts(std::size(cell.q) + 1, 0.0);
    for (int i = 0; i < numDraws; ++i) {
      const double x = ext_rng_simulatePolyaGamma(rng, cell.psi);
      counts[static_cast<std::size_t>(
        std::upper_bound(std::begin(cell.q), std::end(cell.q), x) -
        std::begin(cell.q))] += 1.0;
    }
    double below = 0.0, gap = 0.0;
    for (std::size_t j = 0; j < std::size(cell.q); ++j) {
      below += counts[j];
      gap = std::max(gap, std::fabs(below / numDraws -
                                    static_cast<double>(j + 1) /
                                      static_cast<double>(counts.size())));
    }
    const double p = equalCellsPValue(counts);
    printf("pgunit: |psi| %.1f, chi-square p %.3g, largest gap %.2g\n",
           cell.psi, p, gap);
    leastP = std::min(leastP, p);
    largestGap = std::max(largestGap, gap);
  }
  ext_rng_destroy(rng);
  check(leastP >= 1e-4, "the unit draw's cells hold PG(1, psi)'s shares");
  // 2.2 / sqrt(n) is passed by chance about once in 8,000 times
  check(largestGap <= 2.2 / std::sqrt(numDraws),
        "the unit draw's distribution function is PG(1, psi)'s");
  printf("ok: the unit draw's distribution (least p %.3g, largest gap %.2g)\n",
         leastP, largestGap);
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

/// A head proposal's uniform about exp(-v) and the two bounds that settle most
/// comparisons with it, 1 - v and 1 - v + v^2 / 2, for proposals from v = 0,
/// where the three meet, to v where the bounds say nothing.
void testHeadUniform() {
  ScriptedUniforms uniforms;
  int numApart = 0, numRefused = 0;
  for (double absPsi : {0.0, 1e-3, 1.0, 2.5, std::nextafter(3.125, 0.0)}) {
    const double z = 0.5 * absPsi;
    for (double e : {1e-15, 0.3, 0.9, 0.99, 0.999, 0.9999999, 1.0, 1.01, 1.5,
                     2.5, 3.5, 5.0, 10.0, 20.0}) {
      // the exponential in units of the one that proposes the rate itself,
      // where v is least
      const double first =
        uniformForExponential(e * (kNormalRate - kNormalBound) * kNormalRate);
      const double n = kNormalBound - std::log(first) / kNormalRate;
      const double d = n - kNormalRate;
      const double v = 0.5 * (d * d + z * z / (n * n));
      std::vector<double> tests = around(std::exp(-v));
      for (double middle : {std::exp(-v), 1.0 - v, 1.0 - v + 0.5 * v * v})
        for (double gap : {1e-13, 3e-13, 9e-13, 1.1e-12, 1e-9, 1e-6, 1e-3}) {
          tests.push_back(middle - gap);
          tests.push_back(middle + gap);
        }
      for (double u : tests) {
        if (!(u > 0.0 && u < 1.0)) continue;
        std::size_t numRead;
        if (!agreeOn(uniforms, absPsi, {0.9999, first, u, 0.5}, &numRead))
          ++numApart;
        if (numRead > 4) ++numRefused;
      }
    }
  }
  check(numRefused > 0, "some uniform refuses its head proposal");
  check(numApart == 0, "a head proposal's uniform decides as exp(-v)");
  printf("ok: a head proposal's uniform at its bounds (%d refused)\n",
         numRefused);
}

/// The accepting uniform about 0.99 and about the chance that its proposal is
/// accepted, on proposals of every size. The second term is largest against the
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
  // up to it, from an exponential and a uniform that keeps any proposal of it
  for (double e : {1e-15, 0.05, 0.5, 4.0, 10.0})
    proposals.push_back({0.0, {0.9, uniformForExponential(e), 1e-300}});
  // and from a normal of 0, at about 2 / |psi|; the last two make a
  // subnormal first term and one that is 0
  for (double psi : {3.125, 20.0, 2000.0, 2900.0, 1e6})
    proposals.push_back(
      {psi, {0.9999, kZeroNormalFirst, kZeroNormalSecond, 0.5}});

  std::vector<double> accepting = {std::nextafter(0.99, 0.0), 0.99,
                                   std::nextafter(0.99, 1.0),
                                   std::nextafter(1.0, 0.0)};
  for (int i = 0; i <= 100; ++i) accepting.push_back(0.994 + 1e-5 * i);

  ScriptedUniforms uniforms;
  int numApart = 0, numRefused = 0;
  bool scriptsHold = true, decidesAtChance = true;
  for (const Proposal& proposal : proposals) {
    std::vector<double> script = proposal.script;
    // a half accepts any proposal, so the draw ends where the script does
    script.push_back(0.5);
    const ScriptedDraw accepted =
      uniforms.draw(ext_rng_simulatePolyaGamma, proposal.psi, script);
    scriptsHold = scriptsHold && accepted.numRead == script.size();
    for (double u : accepting) {
      script.back() = u;
      std::size_t numRead;
      if (!agreeOn(uniforms, proposal.psi, script, &numRead)) ++numApart;
      if (numRead > script.size()) ++numRefused;
    }
    // the chance itself, not only the reference's view of it: a uniform just
    // below accepts at once, and one just above refuses
    const double chance = acceptanceProbability(4.0 * accepted.value);
    if (!(chance < 1.0 - 1e-8)) continue;
    for (double gap : {-1e-9, 1e-9}) {
      script.back() = chance + gap;
      const ScriptedDraw decided =
        uniforms.draw(ext_rng_simulatePolyaGamma, proposal.psi, script);
      decidesAtChance =
        decidesAtChance && (decided.numRead == script.size()) == (gap < 0.0) &&
        (decided.value == accepted.value) == (gap < 0.0);
    }
  }
  check(scriptsHold, "each script gives its proposal and accepting uniform");
  check(numRefused > 0, "some accepting uniform refuses its proposal");
  check(numApart == 0, "the accepting uniform decides as the series");
  check(decidesAtChance,
        "a proposal is accepted up to its chance and refused past it");
  printf("ok: the accepting uniform at its bound (%d refused)\n", numRefused);
}

/// After a refusal the next uniform chooses between the head and the tail
/// again: each piece refused, then each chosen, gives the draw of the second
/// choice alone, on both sides of |psi| 3.125.
void testRefusedProposal() {
  // past the chance of each first proposal below, the largest 0.99987, of the
  // 0.4 that a normal of 0 proposes at psi 5
  const double refuse = 0.9999;
  // the tail's probability is 0.02 at 3.125 and more below it
  const double tail = 0.001, head = 0.9999;
  ScriptedUniforms uniforms;
  bool agree = true;
  for (double psi : {0.0, 2.5, std::nextafter(3.125, 0.0), 3.125, 5.0}) {
    // a proposal next to the truncation point: in the tail an exponential near
    // 0; in the head one near 0 and a uniform that keeps it, or a normal of 0
    // and the uniform that keeps its first root
    const std::vector<double> nearTail = {tail, uniformForExponential(1e-3)};
    const std::vector<double> nearHead =
      psi < 3.125
        ? std::vector<double>{head, uniformForExponential(1e-3), 1e-9}
        : std::vector<double>{head, kZeroNormalFirst, kZeroNormalSecond, 1e-9};
    for (const std::vector<double>* first : {&nearTail, &nearHead})
      for (const std::vector<double>* second : {&nearTail, &nearHead}) {
        std::vector<double> alone(*second);
        alone.push_back(0.5);
        std::vector<double> script(*first);
        script.push_back(refuse);
        script.insert(script.end(), alone.begin(), alone.end());
        const ScriptedDraw expected =
          uniforms.draw(ext_rng_simulatePolyaGamma, psi, alone);
        const ScriptedDraw actual =
          uniforms.draw(ext_rng_simulatePolyaGamma, psi, script);
        // a proposal from the tail is past the truncation point
        agree = agree && expected.numRead == alone.size() &&
                (4.0 * expected.value > kTruncationPoint) ==
                  (second == &nearTail);
        agree = agree && actual.numRead == script.size() &&
                actual.value == expected.value;
      }
  }
  check(agree, "a refused proposal goes back to the choice of the piece");
  printf("ok: a refused proposal\n");
}

/// Below |psi| 3.125 a head proposal reads an exponential and a test, and from
/// it on a normal's two uniforms and a root's.
void testProposalSwitch() {
  ScriptedUniforms uniforms;
  bool agree = true;
  for (double sign : {-1.0, 1.0}) {
    const double below = sign * std::nextafter(3.125, 0.0);
    agree = agree &&
            uniforms.draw(ext_rng_simulatePolyaGamma, below,
                          {0.9999, 0.5, 0.5, 0.5}).numRead == 4 &&
            uniforms.draw(ext_rng_simulatePolyaGamma, sign * 3.125,
                          {0.9999, kZeroNormalFirst, kZeroNormalSecond, 0.5,
                           0.5}).numRead == 5;
  }
  check(agree, "the head's proposal changes at |psi| 3.125");
  printf("ok: the proposal on either side of |psi| 3.125\n");
}

/// A user's normal may be +Inf, and from |psi| = 3.125 its proposal is NaN: the
/// draw is that of the normal after it.
void testInfiniteNormal() {
  struct Normals {
    std::vector<double> values;
    std::size_t numRead;
  } normals;
  ext_rng_userFunction uniform, normal;
  uniform.f.stateless = [] { return 0.5; };
  uniform.state = nullptr;
  normal.f.stateful = [](void* state) {
    Normals& self = *static_cast<Normals*>(state);
    return self.values.at(self.numRead++);
  };
  normal.state = &normals;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_USER_UNIFORM, &uniform);
  ext_rng_setStandardNormalAlgorithm(rng, EXT_RNG_STANDARD_NORMAL_USER_NORM,
                                     &normal);
  bool agree = true;
  for (double psi : {3.125, -7.695, 94.0, 1.28e110}) {
    normals = {{0.0}, 0};
    const double expected = ext_rng_simulatePolyaGamma(rng, psi);
    normals = {{std::numeric_limits<double>::infinity(), 0.0}, 0};
    const double actual = ext_rng_simulatePolyaGamma(rng, psi);
    agree = agree && actual == expected && normals.numRead == 2;
  }
  ext_rng_destroy(rng);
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
  testDistribution();
  testTailBounds();
  testBranchUniform();
  testHeadUniform();
  testAcceptingUniform();
  testRefusedProposal();
  testProposalSwitch();
  testInfiniteNormal();
  testLongRun();
}
