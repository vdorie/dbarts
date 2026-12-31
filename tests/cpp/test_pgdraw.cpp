// The Polya-Gamma draws (pgdraw.hpp) and the bounds they decide on
// (pgbounds.hpp), against reference tables generated in mpmath
// (pgdraw_refs.inc):
//
// - the interval arithmetic: each operation's ends strictly beyond the
//   rounded result with the exact result inside, and each library function's
//   ends at least its stated error beyond the library's value;
// - the uniform: its 53 bits from two words, the words themselves, and its
//   thresholds under the worst library;
// - the bounds: the constants, log Gamma's enclosure, and log g's closed-form
//   and left-series enclosures each holding the reference, the fraction's
//   closed upper end pinned at phi 0.3, 0.6 and 0.99 on both sides of 9;
// - the verdict on an enclosure against a uniform's thresholds;
// - the proposals: the inverse-Gaussian and Levy draws against the exact
//   draw from the same normal and uniform;
// - the decision: pins of the paths a try takes (the closed ends at y >= 9
//   and a close call where they leave it, the closed lower end's accept, a
//   close call past the series' 64-term budget, the Levy form's tilt at its
//   value);
// - the quick test ahead of the decision: the decision's own verdict wherever
//   it settles a try, at its edges and at every edge of either; draws, tries,
//   close calls and stream those of the decision alone; most tries settled;
//   and the Levy form's tilt passed to it by the draw;
// - the distribution: the rejection draw of small and whole shapes, the sum of
//   its draws over a shape's pieces and the split against PG(b, psi)'s
//   quantiles, and the first two's moments at large shapes;
// - the rule: the mean draw, the piece's size, and the selector each side of
//   every boundary;
// - the pieces and the split: their draws bitwise as the parts drawn by hand,
//   a close call in any part ending the draw, and the poll.
//
// Draws come from the suite's own generators, so it neither shifts nor is
// shifted by any other suite's.

#include "assert.hpp"
#include "common.hpp"
#include "ddouble.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

#include <external/random.h>

#include <bartcore/pgbounds.hpp>
#include <bartcore/pgdraw.hpp>

namespace {

namespace pg = bartcore::pgdensity;
namespace iv = bartcore::pgdensity::interval;
namespace dd = bartcore::ddouble;

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

struct DdRef {
  double hi, lo;
};
struct LogGammaRef {
  double b, hi, lo;
};
struct LogGRef {
  double b, x, hi, lo;
};
struct InverseGaussianRef {
  double b, absPsi, z, u, y;
};
struct LevyRef {
  double b, z, y;
};
struct QuantileCell {
  // 0: one rejection draw of the shape; 1: the split; 2 and 3: the split and
  // the rejection draws of the shape's pieces where the rule takes each
  int kind;
  double b, psi;
  double q[19];
};

#include "pgdraw_refs.inc"

template <class T, std::size_t N>
constexpr std::size_t countOf(const T (&)[N]) {
  return N;
}

/// Whether [lo, hi] holds the double-double hi + lo, decided exactly to
/// rounding.
bool holds(double lower, double upper, double refHi, double refLo) {
  return (refHi - lower) + refLo >= 0.0 && (upper - refHi) - refLo >= 0.0;
}

bool sameBits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

/// Units in the last place between two positive doubles.
double ulpsApart(double a, double b) {
  return std::fabs(a - b) /
         (std::nextafter(std::min(a, b), kInf) - std::min(a, b));
}

/// The log of the rejection draw's mean tries at shape \p b.
double logMeanTries(double b, double absPsi) {
  return b * std::log1p(std::exp(-absPsi));
}

/// The exact a + b as a double-double, by TwoSum.
void twoSum(double a, double b, double& s, double& e) {
  s = a + b;
  const double bb = s - a;
  e = (a - (s - bb)) + (b - bb);
}

/// Each operation's ends lie strictly beyond its rounded result, and the
/// exact result (TwoSum, or an fma residual) lies inside; each library
/// function's ends lie at least 2^-51 |l| + 2^-1074 beyond the library's
/// value l.
void testIntervalRounding() {
  std::mt19937_64 g(20261215u);
  std::uniform_real_distribution<double> unit(1.0, 2.0);
  std::uniform_int_distribution<int> expo(-200, 200);
  auto operand = [&]() {
    const double v = std::ldexp(unit(g), expo(g));
    return (g() & 1u) ? -v : v;
  };
  const double edges[] = {
    0.0,
    1.0,
    -1.0,
    0x1p-1074,
    -0x1p-1074,
    0x1p-1022,
    -0x1p-1022,
    1e300,
    -1e300,
    0x1.fffffffffffffp+0
  };
  const int numEdges = static_cast<int>(countOf(edges));
  int bad[4] = {0, 0, 0, 0};
  for (int i = 0; i < 20000 + numEdges * numEdges; ++i) {
    const bool edge = i >= 20000;
    const double a = edge ? edges[(i - 20000) / numEdges] : operand();
    const double b = edge ? edges[(i - 20000) % numEdges] : operand();
    double s, e;
    twoSum(a, b, s, e);
    pg::Interval r = iv::add(iv::point(a), iv::point(b));
    bad[0] += !(r.lo < s && s < r.hi && holds(r.lo, r.hi, s, e));
    twoSum(a, -b, s, e);
    r = iv::sub(iv::point(a), iv::point(b));
    bad[1] += !(r.lo < s && s < r.hi && holds(r.lo, r.hi, s, e));
    // an underflowed product's residual is 0, the interval still around it
    const double p = a * b, pe = std::fma(a, b, -p);
    r = iv::mul(iv::point(a), iv::point(b));
    if (std::isfinite(p))
      bad[2] += !(r.lo < p && p < r.hi && holds(r.lo, r.hi, p, pe));
    // the exact quotient is q + rem / b, rem = a - q b exactly
    if (b != 0.0 && std::isfinite(a / b) && std::fabs(a / b) >= 0x1p-1000) {
      const double q = a / b, rem = std::fma(-q, b, a);
      r = iv::div(iv::point(a), iv::point(b));
      bad[3] += !(r.lo < q && q < r.hi && holds(r.lo, r.hi, q, rem / b));
    }
  }
  // the four products of the ends, the least and largest stepped out
  const pg::Interval m =
    iv::mul(pg::Interval{-2.0, 3.0}, pg::Interval{-5.0, 7.0});
  check(
    bad[0] == 0 && bad[1] == 0 && bad[2] == 0 && bad[3] == 0 &&
      m.lo == std::nextafter(-15.0, -kInf) &&
      m.hi == std::nextafter(21.0, kInf),
    "pgdraw: add, sub, mul and div step each end outward past the rounded "
    "result, the exact result inside"
  );

  // the library's log, log1p and exp: 2^-51 relative of a normal result and
  // 2^-1074 absolutely at the least
  auto beyond = [](const pg::Interval& r, double l) {
    const double need = 0x1p-51 * std::fabs(l) + 0x1p-1074;
    return l - r.lo >= need && r.hi - l >= need;
  };
  int libBad = 0;
  for (int i = 0; i < 20000; ++i) {
    const double x = std::ldexp(unit(g), expo(g));
    libBad += !beyond(iv::log(iv::point(x)), std::log(x));
    const double t = std::ldexp(unit(g), expo(g) / 4) - 1.5;
    if (t > -1.0)
      libBad += !beyond(iv::log1p(iv::point(t)), std::log1p(t));
    const double z = 1400.0 * (unit(g) - 1.5);
    const pg::Interval r = iv::exp(iv::point(z));
    const double l = std::exp(z);
    const double need = 0x1p-51 * l + 0x1p-1074;
    libBad += !(r.hi - l >= need && (r.lo == 0.0 || l - r.lo >= need));
  }
  check(
    libBad == 0,
    "pgdraw: log, log1p and exp widen each end at least 2^-51 |l| + 2^-1074 "
    "past the library's value"
  );
}

/// The uniform interval's 53 bits from two words.
void testUniformInterval() {
  // the interval's 53 bits are the first word's 32 and the second's top 21
  std::uint32_t seq[2] = {0xFFFFFFFFu, 0xFFFFF800u};
  int at = 0;
  auto src = [&]() { return seq[at++]; };
  pg::UniformInterval u = pg::drawUniformInterval(src);
  check(u.k == (std::uint64_t{1} << 53) - 1 && u.upper() == 1.0,
        "pgdraw: the uniform interval takes 53 bits from two words");
  // distinct words, so taking the first twice shows
  std::uint32_t seq2[2] = {0x80000000u, 0x00000800u};
  at = 0;
  auto src2 = [&]() { return seq2[at++]; };
  u = pg::drawUniformInterval(src2);
  check(u.k == ((std::uint64_t{1} << 52) | 1u) && at == 2,
        "pgdraw: the uniform interval takes both words, the first word high");
}

/// The uniform's thresholds under the worst library: for l anywhere
/// within u_L |log v| of log v the widened bounds are on their side of
/// log v, and their slack is at most (2 u_L + 2 u) |log v| + 2^-999.
void testThresholds() {
  std::mt19937_64 g(5);
  const double uL = pg::kLibRelErr;
  int outside = 0, wide = 0, n = 0, ownOutside = 0, moved = 0;
  double worstSlack = 0.0;
  for (int i = 0; i < 200000; ++i) {
    std::uint64_t k = (g() >> 11) >> (g() % 53);
    if (k == 0) continue;
    pg::UniformInterval U{k};
    for (int side = 0; side < 2; ++side) {
      const double v = side == 0 ? U.upper() : U.lower();
      if (v == 1.0) continue;
      const dd::DD L = dd::log(dd::DD{v, 0.0});
      const double tolRef = 2.0 * dd::kLogRelErr * std::fabs(L.hi);
      const double lim = uL * std::fabs(L.hi) * (1.0 - 0x1p-50);
      auto dist = [&](double d) { return (d - L.hi) - L.lo; };
      // the doubles farthest below and above log v within u_L |log v|
      double lo = L.hi - lim, hi = L.hi + lim;
      while (std::fabs(dist(lo)) > lim) lo = std::nextafter(lo, L.hi);
      while (std::fabs(dist(hi)) > lim) hi = std::nextafter(hi, L.hi);
      while (std::fabs(dist(std::nextafter(lo, -kInf))) <= lim) lo = std::nextafter(lo, -kInf);
      while (std::fabs(dist(std::nextafter(hi, kInf))) <= lim) hi = std::nextafter(hi, kInf);
      ++n;
      if (side == 0) {
        outside += dist(pg::interval::libraryUp(lo)) < -tolRef;
        double s = dist(pg::interval::libraryUp(hi));
        worstSlack = std::max(worstSlack, s / std::fabs(L.hi));
        wide += s > (2.0 * uL + 2.0 * pg::kU) * (1.0 + 0x1p-40) * std::fabs(L.hi) + 0x1p-999;
        ownOutside += dist(U.logUpperUp()) < -tolRef;
        // a decision reads the thresholds: the widened logs above, the
        // accept's capped at 0
        moved += U.thresholds().accept !=
                 std::min(0.0, pg::interval::libraryUp(std::log(v)));
      } else {
        outside += dist(pg::interval::libraryDown(hi)) > tolRef;
        double s = -dist(pg::interval::libraryDown(lo));
        worstSlack = std::max(worstSlack, s / std::fabs(L.hi));
        wide += s > (2.0 * uL + 2.0 * pg::kU) * (1.0 + 0x1p-40) * std::fabs(L.hi) + 0x1p-999;
        ownOutside += dist(U.logLowerDown()) > tolRef;
        moved += U.thresholds().reject != pg::interval::libraryDown(std::log(v));
      }
    }
  }
  printf("pgdraw thresholds: %d bounds under the worst library, %d on the wrong side, %d too wide, "
         "worst slack %.4f (2 u_L + 2 u) |log v|; with this library %d on the wrong side\n",
         n, outside, wide, worstSlack / (2.0 * uL + 2.0 * pg::kU), ownOutside);
  check(outside == 0 && ownOutside == 0,
        "pgdraw: the uniform's log bounds hold under any library within u_L");
  check(wide == 0, "pgdraw: the uniform's log bounds are within their stated slack");
  check(moved == 0,
        "pgdraw: the decision's thresholds are the uniform's widened log bounds");

  // the widening's sufficient condition, exact in doubles and with no
  // reference: d = widenUp(l) - l and l - widenDown(l) are exact (Sterbenz),
  // and d (1 - u_L) >= u_L |l| is decided by a twoSum, at l on both sides of
  // powers of two and at random l
  auto enough = [&](double d, double l) {
    double b = d * uL, c = uL * std::fabs(l);
    double s = b + c, bb = s - b, e = (b - (s - bb)) + (c - bb);
    return d > s || (d == s && e <= 0.0);
  };
  int nExact = 0, short_ = 0;
  auto exact = [&](double l) {
    nExact += 2;
    short_ += !enough(pg::interval::libraryUp(l) - l, l);
    short_ += !enough(l - pg::interval::libraryDown(l), l);
  };
  for (int k = -60; k < 7; ++k) {
    double a = -std::ldexp(1.0, k), c = a;
    for (int j = 0; j < 300; ++j) {
      exact(a);
      a = std::nextafter(a, -kInf);
      c = std::nextafter(c, 0.0);
      exact(c);
    }
  }
  std::mt19937_64 g2(3);
  std::uniform_real_distribution<double> U12(1.0, 2.0);
  for (int i = 0; i < 100000; ++i) exact(-std::ldexp(U12(g2), static_cast<int>(g2() % 66) - 60));
  printf("pgdraw thresholds: the widening checked exactly at %d bounds, %d short of u_L |l| / (1 - u_L)\n",
         nExact, short_);
  check(short_ == 0, "pgdraw: the widening covers u_L |l| / (1 - u_L), exactly in doubles");
  check(pg::UniformInterval{0}.logLowerDown() == -kInf &&
            pg::UniformInterval{(std::uint64_t{1} << 53) - 1}.logUpperUp() > 0.0,
        "pgdraw: log U- is -inf at k = 0 and log U+ above 0 at U+ = 1");
}

/// The word source against the Mersenne Twister's uniforms: each word w is
/// the uniform's 32 bits, u = w 2^-32 exactly.
void testWordSource() {
  ext_rng* r1 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng* r2 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(r1, 99u);
  ext_rng_setSeed(r2, 99u);
  pg::ExtRngWordSource words{r1};
  int differ = 0;
  for (int i = 0; i < 100000; ++i) {
    std::uint32_t w = words();
    double u = ext_rng_simulateContinuousUniform(r2);
    differ += !(w == 0 ? u < 0x1p-32 : std::ldexp(static_cast<double>(w), -32) == u);
  }
  ext_rng_destroy(r1);
  ext_rng_destroy(r2);
  check(differ == 0, "pgdraw: the word source's words are the Mersenne Twister's uniforms' bits");
}

void testConstants() {
  const double values[] = {
    pg::kLog2Pi,
    pg::kHalfLog2Pi,
    pg::kHalfPiSquared,
    pg::kThreePiSquared,
    pg::kThreeHalvesPiSquared,
    pg::kLog2PiSquared,
    pg::kPhiF
  };
  static_assert(
    countOf(values) == countOf(kDrawConstants),
    "one reference per constant"
  );
  for (std::size_t i = 0; i < countOf(values); ++i) {
    check(
      sameBits(values[i], kDrawConstants[i].hi),
      "pgdraw: each constant is its value's nearest double"
    );
    const pg::Interval c = iv::constant(values[i]);
    check(
      holds(c.lo, c.hi, kDrawConstants[i].hi, kDrawConstants[i].lo),
      "pgdraw: each constant's interval holds it"
    );
  }
}

void testLogGamma() {
  double worst = 0.0;
  for (const LogGammaRef& r : kLogGammaRefs) {
    const pg::Interval e = pg::logGamma(r.b);
    check(
      holds(e.lo, e.hi, r.hi, r.lo),
      "pgdraw: log Gamma's enclosure holds the reference"
    );
    if (r.b < 0x1p1013)
      worst = std::max(worst, (e.hi - e.lo) / std::max(1.0, std::fabs(r.hi)));
  }
  check(
    worst < 1e-12,
    "pgdraw: log Gamma's enclosure within 1e-12 relative below 2^1013"
  );
  const pg::Interval big = pg::logGamma(0x1p1014);
  check(
    big.lo == 0x1p1023 && big.hi == kInf,
    "pgdraw: log Gamma from 2^1014 is [2^1023, inf)"
  );
  std::printf("pgdraw: log Gamma's widest relative enclosure %.3g\n", worst);
}

/// log g's enclosures against the references: the closed form's upper end at
/// every x, its lower end at b <= 1 and x < 9, and the left series' bracket
/// wherever it starts.
void testLogG() {
  int closedLower = 0, seriesBrackets = 0;
  double worstSeries = 0.0;
  for (const LogGRef& r : kLogGRefs) {
    const pg::Interval closed = pg::logGClosed(r.b, r.x);
    check(
      holds(-kInf, closed.hi, r.hi, r.lo),
      "pgdraw: the closed upper end of log g holds the reference"
    );
    check(std::isfinite(closed.hi), "pgdraw: the closed upper end is finite");
    if (closed.lo > -kInf) {
      ++closedLower;
      check(r.b <= 1.0, "pgdraw: the closed lower end only at b <= 1");
      check(
        holds(closed.lo, kInf, r.hi, r.lo),
        "pgdraw: the closed lower end of log g holds the reference"
      );
    }
    pg::LeftSeries s;
    if (!s.start(r.b, r.x))
      continue;
    while (!s.done())
      s.next();
    const pg::Interval bracket = iv::log(pg::Interval{s.lower(), s.upper()});
    check(
      holds(bracket.lo, bracket.hi, r.hi, r.lo),
      "pgdraw: the left series brackets log g"
    );
    if (bracket.lo > -kInf) {
      ++seriesBrackets;
      worstSeries = std::max(worstSeries, bracket.hi - bracket.lo);
    }
  }
  check(
    closedLower >= 10,
    "pgdraw: the closed lower end reached at ten or more references"
  );
  check(
    seriesBrackets >= 20,
    "pgdraw: the series brackets twenty or more references from both sides"
  );
  std::printf(
    "pgdraw: %d closed lower ends, %d two-sided series brackets (widest %.3g "
    "in log g)\n",
    closedLower,
    seriesBrackets,
    worstSeries
  );
}

/// LeftSeries::firstValidIndex against the corollary's closed form, formed
/// here in long double away from each boundary: 0 at x <= x_L(b) or x <= 1 +
/// 2/b, else m - 1 for the least m >= 2 with x <= (m + 1)(2m + b) / (2b), and
/// kMaxTerms + 1 past the budget.
void testFirstValidIndex() {
  constexpr int kMax = pg::LeftSeries::kMaxTerms;
  int pinned = 0, wrong = 0, past = 0, interior = 0;
  for (double b : {0.05, 0.3, 0.9, 1.0, 2.5, 8.0, 40.0}) {
    const long double B = b;
    const long double xL =
      (B + 1.0L) / (2.0L * std::log(std::max(1.0L, B) * (1.0L + 2.0L / B)));
    auto bound = [&](long double m) {
      return (m + 1.0L) * (2.0L * m + B) / (2.0L * B);
    };
    for (double x = 0.05; x < 5e3; x *= 1.07) {
      const long double X = x;
      if (std::fabs(X / xL - 1.0L) < 1e-12L)
        continue;
      int expected = 0;
      if (X > xL) {
        long double m = 1.0L;
        while (X > bound(m) && m <= kMax + 1.0L)
          m += 1.0L;
        if (
          std::fabs(X / bound(m) - 1.0L) < 1e-12L ||
          (m > 1.0L && std::fabs(X / bound(m - 1.0L) - 1.0L) < 1e-12L)
        )
          continue;
        expected = m > kMax + 1.0L ? kMax + 1 : (m == 1.0L ? 0 : int(m) - 1);
      }
      ++pinned;
      past += expected == kMax + 1;
      interior += expected > 0 && expected <= kMax;
      wrong += pg::LeftSeries::firstValidIndex(b, x) != expected;
    }
  }
  std::printf(
    "pgdraw: firstValidIndex at %d points, %d past the first term and %d "
    "past the budget, %d wrong\n",
    pinned,
    interior,
    past,
    wrong
  );
  check(
    wrong == 0 && interior >= 100 && past >= 10,
    "pgdraw: the left series' least valid index is the closed form's"
  );
}

/// The fraction's closed upper end where it decides: phi 0.3, 0.6 and 0.99,
/// y from 1 + 2/phi to past 9: it must hold the reference, which a dropped
/// positive term breaks, and lie within 1/2 of it in log g.
void testUpperEndPins() {
  int pins = 0;
  double worst = 0.0;
  for (const LogGRef& r : kLogGRefs) {
    if (!(r.b == 0.3 || r.b == 0.6 || r.b == 0.99) || r.x < 1.0 + 2.0 / r.b)
      continue;
    ++pins;
    const double upper = pg::logGClosed(r.b, r.x).hi;
    check(
      holds(-kInf, upper, r.hi, r.lo),
      "pgdraw: the fraction's upper end holds log g at its pins"
    );
    worst = std::max(worst, upper - r.hi);
  }
  check(pins == 20, "pgdraw: twenty upper-end pins");
  check(
    worst < 0.5,
    "pgdraw: the fraction's upper end within 1/2 of log g at its pins"
  );
  std::printf(
    "pgdraw: the fraction's upper end at most %.3g above log g at %d pins\n",
    worst,
    pins
  );
}

void testProposals() {
  for (const InverseGaussianRef& r : kInverseGaussianRefs) {
    const double y =
      pg::inverseGaussianDraw(r.b, r.absPsi, r.b * r.absPsi, r.z, r.u);
    if (!(ulpsApart(y, r.y) <= 8.0))
      std::printf(
        "pgdraw: IG at b %a psi %a: %a against %a\n",
        r.b,
        r.absPsi,
        y,
        r.y
      );
    check(
      ulpsApart(y, r.y) <= 8.0,
      "pgdraw: the inverse-Gaussian draw within 8 units of the exact root"
    );
  }
  for (const LevyRef& r : kLevyRefs)
    check(
      ulpsApart(pg::levyDraw(r.b, r.z), r.y) <= 3.0,
      "pgdraw: the Levy draw within 3 units of the exact draw"
    );
  check(pg::levyDraw(1.0, 0.0) == kInf, "pgdraw: the Levy draw at z 0 is +inf");
  check(
    pg::levyDraw(1.0, 1e-300) == kInf,
    "pgdraw: the Levy draw past the largest double is +inf"
  );
}

/// The verdict on an enclosure of log r under the thresholds -1 to accept and
/// -3 to reject: each end decides from its threshold on, a one-sided enclosure
/// on its finite side, and one that reaches neither is left undecided.
void testVerdict() {
  using V = pg::Verdict;
  auto decide = [](double lo, double hi) {
    return pg::decide(pg::Interval{lo, hi}, pg::Thresholds{-1.0, -3.0});
  };
  check(
    decide(-1.0, -0.4) == V::accept &&
      decide(std::nextafter(-1.0, -2.0), -0.4) == V::undecided &&
      decide(-4.0, -3.0) == V::reject &&
      decide(-4.0, std::nextafter(-3.0, 0.0)) == V::undecided,
    "pgdraw: an enclosure decides once its end reaches the threshold"
  );
  check(
    decide(0.0, kInf) == V::accept && decide(-kInf, -5.0) == V::reject &&
      decide(-2.0, kInf) == V::undecided && decide(-kInf, 0.0) == V::undecided,
    "pgdraw: a one-sided enclosure decides on its finite side alone"
  );
}

/// Thresholds of a uniform at u, as drawUniformInterval's would be: an
/// accept from log u up, a reject from log u down.
pg::Thresholds thresholdsAt(double u) {
  const double l = std::log(u);
  return pg::Thresholds{
    std::min(0.0, l + 1e-12 * std::fabs(l)),
    l - 1e-12 * std::fabs(l)
  };
}

void testDecisionPins() {
  const pg::Thresholds tiny = thresholdsAt(1e-300);

  // phi 0.5 at y >= 9: the closed ends decide with no series, and where they
  // do not the try is a close call, not a loop
  pg::TryDecision d = pg::decideTry(0.5, 0.0, false, 20.0, tiny, 0.0);
  check(
    d.verdict == pg::Verdict::accept && d.terms == 0,
    "pgdraw: phi 0.5 at y 20 and U 1e-300 is accepted by the closed lower end"
  );
  const pg::Interval at20 = pg::logGClosed(0.5, 20.0);
  d = pg::decideTry(
    0.5,
    0.0,
    false,
    20.0,
    pg::Thresholds{at20.hi, at20.lo - 1.0},
    0.0
  );
  check(
    d.verdict == pg::Verdict::undecided,
    "pgdraw: phi 0.5 at y 20 with U inside the closed ends is a close call"
  );
  check(d.terms == 0, "pgdraw: phi 0.5 at y 20 forms no term");

  // phi 0.5 at 1 + 2/phi <= y < 9: the closed lower end decides the accept
  const double lowerAt6 = pg::logGClosed(0.5, 6.0).lo;
  check(
    std::isfinite(lowerAt6),
    "pgdraw: the closed lower end at phi 0.5, y 6 is finite"
  );
  d = pg::decideTry(
    0.5,
    0.0,
    false,
    6.0,
    pg::Thresholds{lowerAt6 - 1e-6, lowerAt6 - 2e-6},
    0.0
  );
  check(
    d.verdict == pg::Verdict::accept && d.terms == 0,
    "pgdraw: phi 0.5 at y 6 is accepted by the closed lower end, before any "
    "term"
  );

  // b 2 at y 100, where log g is near -500: the terms still move the sum at
  // 64, so the budget ends the try
  d = pg::decideTry(2.0, 0.0, false, 100.0, tiny, 0.0);
  check(
    d.terms == pg::LeftSeries::kMaxTerms &&
      d.verdict == pg::Verdict::undecided,
    "pgdraw: b 2 at y 100 and U 1e-300 spends the 64-term budget and is a "
    "close call"
  );

  // the Levy form's tilt: g(1e-3) is near 1 at b 1e-10, the tilt e^-500
  const pg::Thresholds half = thresholdsAt(0.5);
  d = pg::decideTry(1e-10, 1e3, true, 1e-3, half, 0.0);
  check(
    d.verdict == pg::Verdict::reject,
    "pgdraw: the Levy form's tilt rejects y 1e-3 at b 1e-10, psi 1e3"
  );
  d = pg::decideTry(1e-10, 0.0, true, 1e-3, half, 0.0);
  check(
    d.verdict == pg::Verdict::accept,
    "pgdraw: without a tilt y 1e-3 at b 1e-10 is accepted"
  );
  // its value: at U 1/2 the tilt psi^2 y / 2 decides each side of log 2
  d = pg::decideTry(1e-10, 1e3, true, 1.3e-6, half, 0.0);
  check(
    d.verdict == pg::Verdict::accept,
    "pgdraw: the tilt at psi^2 y / 2 = 0.65 accepts at U 1/2"
  );
  d = pg::decideTry(1e-10, 1e3, true, 1.5e-6, half, 0.0);
  check(
    d.verdict == pg::Verdict::reject,
    "pgdraw: the tilt at psi^2 y / 2 = 0.75 rejects at U 1/2"
  );

  // +inf is rejected before any term
  d = pg::decideTry(0.5, 0.0, true, kInf, half, 0.0);
  check(
    d.verdict == pg::Verdict::reject && d.terms == 0,
    "pgdraw: a draw of +inf is rejected outright"
  );
}

/// decideQuickly against decideTry alone at one try, false where it settles
/// the try the other way or settles one that decideTry does not.
bool quickAgrees(
  double b,
  double absPsi,
  double y,
  const pg::UniformInterval& U
) {
  const bool levy = b * absPsi < pg::kLevyEdge;
  const pg::Verdict quick = pg::decideQuickly(b, absPsi, levy, y, U);
  if (quick == pg::Verdict::undecided ||
      quick == pg::decideTry(b, absPsi, levy, y, U.thresholds(), 0.0).verdict)
    return true;
  std::printf(
    "pgdraw: decideQuickly differs at b %.17g psi %.17g y %.17g k %llu\n",
    b,
    absPsi,
    y,
    static_cast<unsigned long long>(U.k)
  );
  return false;
}

/// quickAgrees at one (b, |psi|, y), at uniforms on both sides of its own
/// threshold, random ones, and the last it accepts and the first it rejects,
/// found by bisection, with two neighbors on each side: a margin that does not
/// cover the rounding shows there alone.
bool quickAgreesAtEdges(
  double b,
  double absPsi,
  double y,
  std::mt19937_64& g
) {
  constexpr std::int64_t numUniforms = std::int64_t{1} << 53;
  constexpr std::int64_t threshold = std::int64_t{1} << 40;
  auto agrees = [&](std::int64_t k) {
    return k < 0 || k >= numUniforms ||
           quickAgrees(
             b,
             absPsi,
             y,
             pg::UniformInterval{static_cast<std::uint64_t>(k)}
           );
  };
  for (std::int64_t k :
       {std::int64_t{0},
        std::int64_t{1},
        threshold - 1,
        threshold,
        threshold + 1,
        numUniforms - 1})
    if (!agrees(k)) return false;
  for (int i = 0; i < 8; ++i)
    if (!agrees(static_cast<std::int64_t>(g() >> 11))) return false;

  // the first uniform at which the quick test no longer accepts, and the first
  // it rejects: its verdict runs accept, undecided, reject as the uniform grows
  auto firstPast = [&](auto&& before) {
    std::int64_t lo = 0, hi = numUniforms;
    while (lo < hi) {
      const std::int64_t mid = lo + (hi - lo) / 2;
      const pg::UniformInterval U{static_cast<std::uint64_t>(mid)};
      if (before(pg::decideQuickly(b, absPsi, b * absPsi < pg::kLevyEdge, y, U)
          ))
        lo = mid + 1;
      else
        hi = mid;
    }
    return lo;
  };
  const std::int64_t edges[] = {
    firstPast([](pg::Verdict v) { return v == pg::Verdict::accept; }),
    firstPast([](pg::Verdict v) { return v != pg::Verdict::reject; })
  };
  for (std::int64_t edge : edges)
    for (std::int64_t k = edge - 3; k <= edge + 2; ++k)
      if (!agrees(k)) return false;
  return true;
}

/// Wherever decideQuickly settles a try, decideTry settles it alike: over
/// shapes from the smallest double to the last below 2^52, and proposals to
/// +inf with those next to each edge of either test.
void testQuickVerdicts() {
  const double shapes[] = {
    0x1p-1074, 1e-300, 1e-19, 1e-10, 0x1p-17, 0x1p-16, 1e-3, 0.1, 0.3, 0.5, 0.7,
    0.9, 0.99, 1.0 - 0x1p-53, 1.0, 1.0 + 0x1p-52, 1.5, 2.5, 8.0, 30.0, 100.5,
    1e4, 1e8, 0x1p52 - 1.0
  };
  std::mt19937_64 g(20261226u);
  bool same = true;
  for (double b : shapes) {
    // g reaches 2^-13, the least uniform rejected past y = 3, at y = 2.695 for
    // b = 1: 2.6 and 2.69 lie between there and the edge's safe side
    std::vector<double> ys = {
      0x1p-1074, 1e-310, 0x1p-1022, 1e-100, 1e-3, 0.02, 0.05, 0.1, 0.2, 0.3,
      0.5, 0.64, 0.8, 1.0, 1.5, 2.0, 2.5, 2.6, 2.69, 2.9, 3.5, 5.0, 12.0, 40.0,
      1e3, 1e10, 1e300, std::numeric_limits<double>::max(), kInf
    };
    auto addWithNeighbors = [&](double y) {
      ys.insert(ys.end(), {std::nextafter(y, 0.0), y, std::nextafter(y, kInf)});
    };
    addWithNeighbors(3.0);
    addWithNeighbors(9.0);
    if (1.0 + 2.0 / b < 1e300) addWithNeighbors(1.0 + 2.0 / b);
    // t_1 = e^-d, from next to 1 down
    if (b >= 1.0)
      for (double d : {1e-9, 1e-3, 0.05, 0.3, 1.0, 3.0, 10.0, 30.0})
        ys.push_back((1.0 + b) / (2.0 * (std::log(2.0 + b) + d)));

    // psi 0, far inside the Levy form, next to its edge, and past it
    for (double absPsi :
         {0.0, 1e-3 * pg::kLevyEdge / b, 0.999 * pg::kLevyEdge / b, 5.0}) {
      if (!std::isfinite(absPsi)) continue;
      std::vector<double> all = ys;
      if (absPsi > 0.0 && b * absPsi < pg::kLevyEdge)
        for (double tilt : {1e-9, 1e-3, 0.3, 0.9, 1.1})
          all.push_back(2.0 * tilt / absPsi / absPsi);
      for (double y : all) {
        if (!(y >= pg::kSmallestDraw)) continue;
        same = same && quickAgreesAtEdges(b, absPsi, y, g);
      }
    }
  }
  check(same, "pgdraw: decideQuickly settles no try but as decideTry does");
}

/// The rejection draw is the one that decides every try by decideTry, its
/// value, tries, close calls and stream alike, and decideQuickly settles all
/// but one in a thousand of the tries at the shapes a fraction takes.
void testQuickDraws() {
  struct Cell {
    double b, absPsi;
    int numDraws;
    bool mostlyQuick;
  };
  const Cell cells[] = {
    {1e-300, 0.5, 5000, false},
    {1e-5, 0.0, 20000, false},
    {1e-5, 0.09, 20000, false},
    {1e-8, 60.0, 20000, false},
    {0.1, 0.5, 20000, false},
    {0.5, 0.0, 20000, true},
    {0.5, 0.5, 20000, true},
    {0.9, 0.0, 20000, true},
    {0.9, 0.5, 20000, true},
    {0.999, 0.2, 20000, false},
    {0.5, 3.5, 20000, false},
    {8.0, 7.0, 20000, false},
    {30.0, 5.0, 20000, false},
    {100.0, 6.0, 5000, false},
    {5e3, 10.0, 1000, false}
  };
  for (const Cell& cell : cells) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng* hand = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng_setSeed(rng, 26u);
    ext_rng_setSeed(hand, 26u);
    pg::ExtRngWordSource words{rng}, handWords{hand};
    const double b = cell.b, absPsi = cell.absPsi, p = b * absPsi;
    const bool levy = p < pg::kLevyEdge;
    long numTries = 0, numQuick = 0;
    bool same = true;
    for (int i = 0; same && i < cell.numDraws; ++i) {
      const pg::FreshDraw r = pg::drawRejection(b, absPsi, rng, words, 0.0);
      double y = 0.0;
      pg::Verdict verdict = pg::Verdict::reject;
      long tries = 0;
      while (verdict == pg::Verdict::reject) {
        ++tries;
        const double z = ext_rng_simulateStandardNormal(hand);
        y = levy ? pg::levyDraw(b, z)
                 : pg::inverseGaussianDraw(
                     b,
                     absPsi,
                     p,
                     z,
                     ext_rng_simulateContinuousUniform(hand)
                   );
        const pg::UniformInterval U = pg::drawUniformInterval(handWords);
        if (y < pg::kSmallestDraw) {
          y = pg::kSmallestDraw;
          verdict = pg::Verdict::accept;
          break;
        }
        verdict =
          pg::decideTry(b, absPsi, levy, y, U.thresholds(), 0.0).verdict;
        numQuick += pg::decideQuickly(b, absPsi, levy, y, U) !=
                    pg::Verdict::undecided;
      }
      numTries += tries;
      const bool closeCall = verdict == pg::Verdict::undecided;
      same = (closeCall || sameBits(r.omega, y)) && r.tries == tries &&
             r.closeCall == closeCall;
    }
    same = same && ext_rng_simulateContinuousUniform(rng) ==
                     ext_rng_simulateContinuousUniform(hand);
    if (!same || (cell.mostlyQuick && numQuick < 0.999 * numTries))
      std::printf(
        "pgdraw: b %g psi %g, %ld of %ld tries settled quickly\n",
        b,
        absPsi,
        numQuick,
        numTries
      );
    check(
      same,
      "pgdraw: the rejection draw is the one decideTry alone would make"
    );
    check(
      !cell.mostlyQuick || numQuick >= 0.999 * numTries,
      "pgdraw: decideQuickly settles 99.9 percent of a fraction's tries"
    );
    ext_rng_destroy(rng);
    ext_rng_destroy(hand);
  }
}

/// 32-bit words from a list, for a uniform a test chooses.
struct ListedWords {
  const std::uint32_t* next;
  std::uint32_t operator()() { return *next++; }
};

/// The rejection draw passes its tilt to the decision under the Levy form: it
/// rejects a uniform halfway between exp(-s) g and g and accepts the next. The
/// tilt s lies between 2e-8 and 5e-7, where a random uniform falls in that gap
/// too seldom for testQuickDraws, and decideQuickly's margin is under a tenth
/// of the half.
void testLevyTiltAtDraw() {
  const double b = 1e-5, absPsi = 0.95 * pg::kLevyEdge / b;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);

  // stop short of the first normal small enough for a tilt of that size
  ext_rng_setSeed(rng, 26u);
  int numSkipped = -1;
  double z;
  do {
    z = std::fabs(ext_rng_simulateStandardNormal(rng));
    ++numSkipped;
  } while (z < 5e-4 || z > 2e-3);
  ext_rng_setSeed(rng, 26u);
  for (int i = 0; i < numSkipped; ++i)
    ext_rng_simulateStandardNormal(rng);

  // the proposal is below 1e-4, where g is 1 to rounding
  const double tilt = 0.5 * absPsi * absPsi * pg::levyDraw(b, z);
  const auto k = static_cast<std::uint64_t>(std::ldexp(1.0 - 0.5 * tilt, 53));
  const std::uint32_t list[] = {
    static_cast<std::uint32_t>(k >> 21),
    static_cast<std::uint32_t>(k << 11),
    0x80000000u, // the second try's uniform, 1/2
    0u
  };
  ListedWords words{list};
  const pg::FreshDraw r = pg::drawRejection(b, absPsi, rng, words, 0.0);
  check(
    r.tries == 2 && !r.closeCall && r.omega > 0.0,
    "pgdraw: the rejection draw's Levy try is decided with its tilt"
  );
  ext_rng_destroy(rng);
}

/// The chi-square test of draws against a cell's 19 quantiles.
double
quantilePValue(const QuantileCell& cell, const std::vector<double>& draws) {
  std::vector<double> counts(20, 0.0);
  for (double y : draws)
    counts[static_cast<std::size_t>(
      std::upper_bound(cell.q, cell.q + 19, y) - cell.q
    )] += 1.0;
  return equalCellsPValue(counts);
}

/// The shapes drawPieces cuts \p b in at \p absPsi, formed by a remainder where
/// it subtracts: equal pieces, then what is left, over again for each of the
/// equal parts of a \p b of 2^52 or more.
std::vector<double> pieceShapes(double b, double absPsi) {
  const int halvings = std::max(0, std::ilogb(b) - 51);
  const double part = std::ldexp(b, -halvings);
  const double piece = pg::rejectionPiece(absPsi);
  const double rest = std::fmod(part, piece);
  std::vector<double> shapes;
  for (int k = 0; k < 1 << halvings; ++k) {
    shapes.insert(
      shapes.end(),
      static_cast<std::size_t>(std::round((part - rest) / piece)),
      piece
    );
    if (rest > 0.0)
      shapes.push_back(rest);
  }
  return shapes;
}

/// Each draw against PG(b, psi)'s quantiles, and the rejection draws' tries
/// against the mean their proposals imply.
void testQuantiles() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20261215u);
  pg::ExtRngWordSource words{rng};
  TallyPoll poll;
  constexpr std::size_t numDraws = 100000;
  std::vector<double> draws(numDraws);
  double worstP = 1.0;
  for (const QuantileCell& cell : kQuantileCells) {
    const char* names[] = {"rejection", "split", "split", "pieces"};
    const double absPsi = std::fabs(cell.psi);
    if (cell.kind >= 2)
      check(
        pg::selectLatentDraw(cell.b, cell.psi) ==
          (cell.kind == 3 ? pg::LatentDraw::rejection : pg::LatentDraw::split),
        "pgdraw: a quantile cell of the rule's is on the side it is for"
      );
    long closeCalls = 0, tries = 0;
    for (double& y : draws) {
      pg::FreshDraw r;
      if (cell.kind == 0)
        r = pg::drawRejection(cell.b, absPsi, rng, words, 0.0);
      else if (cell.kind == 3)
        pg::drawPieces(cell.b, absPsi, rng, words, poll, 0.0, r);
      else
        pg::drawSplit(cell.b, cell.psi, rng, words, poll, 0.0, r);
      closeCalls += r.closeCall;
      tries += r.tries;
      y = r.omega;
    }
    const double pValue = quantilePValue(cell, draws);
    worstP = std::min(worstP, pValue);
    if (pValue < 1e-6 || closeCalls > 0)
      std::printf(
        "pgdraw: %s at b %g, psi %g: p %.3g, %ld close calls\n",
        names[cell.kind],
        cell.b,
        cell.psi,
        pValue,
        closeCalls
      );
    check(pValue >= 1e-6, "pgdraw: draws match PG(b, psi)'s quantiles");
    check(closeCalls == 0, "pgdraw: no close call in a quantile cell");
    if (cell.kind == 0 || cell.kind == 3) {
      // The tries past one a part: their mean (1 + e^-|psi|)^s - 1 at a part's
      // shape s, or (2 cosh(psi / 2))^s - 1 under the Levy form, whose proposal
      // leaves the tilt to the test. The limit's 10 are for the cells that
      // expect far less than one, whose few are not near normal.
      const std::vector<double> parts = cell.kind == 0
                                          ? std::vector<double>{cell.b}
                                          : pieceShapes(cell.b, absPsi);
      double extraMean = 0.0, extraVariance = 0.0;
      for (double shape : parts) {
        const double tilt = shape * absPsi;
        const double extra = std::expm1(
          logMeanTries(shape, absPsi) +
          (tilt < pg::kLevyEdge ? 0.5 * tilt : 0.0)
        );
        extraMean += extra;
        extraVariance += extra * (1.0 + extra);
      }
      const double past =
        static_cast<double>(tries) -
        static_cast<double>(numDraws) * static_cast<double>(parts.size());
      check(
        std::fabs(past - numDraws * extraMean) <=
          5.0 * std::sqrt(numDraws * extraVariance) + 10.0,
        "pgdraw: the rejection draws' tries average what the proposal implies"
      );
    }
  }
  std::printf(
    "pgdraw: %zu quantile cells, least p %.3g\n",
    countOf(kQuantileCells),
    worstP
  );
  ext_rng_destroy(rng);
}

/// PG(b, psi)'s mean and variance.
double pgMean(double b, double c) {
  return c == 0.0 ? 0.25 * b : b * std::tanh(0.5 * c) / (2.0 * c);
}
double pgVariance(double b, double c) {
  if (c == 0.0)
    return b / 24.0;
  const double ch = std::cosh(0.5 * c);
  return b * (std::sinh(c) - c) / (4.0 * c * c * c * ch * ch);
}

/// The mean and variance at shapes whose quantiles are out of reach: the sum of
/// the pieces the rule cuts them in, 1 to 68 of them.
void testLargeShapeMoments() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 6u);
  pg::ExtRngWordSource words{rng};
  TallyPoll poll;
  constexpr long numDraws = 20000;
  struct Cell {
    double b, psi;
  };
  const Cell cells[] = {
    {5e3, 7.42},
    {5e4, 8.0},
    {1e6, 12.73},
    {1e6, 16.0},
    {1e9, 20.74},
    {1e9, 23.0},
    {1e16, 36.0}
  };
  for (const Cell& cell : cells) {
    const double b = cell.b, c = cell.psi;
    double sum = 0.0, sumSquares = 0.0;
    long closeCalls = 0, tries = 0;
    const double mean = pgMean(b, c), variance = pgVariance(b, c);
    for (long i = 0; i < numDraws; ++i) {
      pg::FreshDraw r;
      pg::drawPieces(b, c, rng, words, poll, 0.0, r);
      closeCalls += r.closeCall;
      tries += r.tries;
      const double centered = r.omega - mean;
      sum += centered;
      sumSquares += centered * centered;
    }
    const double meanError = (sum / numDraws) / std::sqrt(variance / numDraws);
    const double varianceRatio = (sumSquares / numDraws) / variance;
    std::printf(
      "pgdraw: rejection at b %g, psi %g, %zu parts, %.3g tries a draw: mean "
      "%.3g sd off, variance ratio %.4f, %ld close calls\n",
      b,
      c,
      pieceShapes(b, c).size(),
      static_cast<double>(tries) / numDraws,
      meanError,
      varianceRatio,
      closeCalls
    );
    check(
      closeCalls == 0,
      "pgdraw: no close call in the rejection draws at a large shape"
    );
    check(
      std::fabs(meanError) < 4.5,
      "pgdraw: the rejection draws at a large shape have PG(b, psi)'s mean"
    );
    // var of the sample variance over variance^2 is about 2 / n near normal
    check(
      std::fabs(varianceRatio - 1.0) < 4.5 * std::sqrt(2.0 / numDraws),
      "pgdraw: the rejection draws at a large shape have PG(b, psi)'s variance"
    );
  }
  ext_rng_destroy(rng);
}

/// A shape past a million where the rule sums units: the mean and variance of a
/// few such sums, each of a million units and a fraction.
void testLargeSplitMoments() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 8u);
  pg::ExtRngWordSource words{rng};
  TallyPoll poll;
  constexpr int numDraws = 50;
  const double b = 1e6 + 1.5, psi = 1.0;
  double sum = 0.0, sumSquares = 0.0;
  for (int i = 0; i < numDraws; ++i) {
    pg::FreshDraw r;
    pg::drawSplit(b, psi, rng, words, poll, 0.0, r);
    const double z = (r.omega - pgMean(b, psi)) / std::sqrt(pgVariance(b, psi));
    sum += z;
    sumSquares += z * z;
  }
  std::printf(
    "pgdraw: split at b %.1f: mean %.3g sd off, variance ratio %.3f\n",
    b,
    sum / std::sqrt(numDraws),
    sumSquares / numDraws
  );
  check(
    std::fabs(sum) < 4.5 * std::sqrt(numDraws) &&
      std::fabs(sumSquares / numDraws - 1.0) < 4.5 * std::sqrt(2.0 / numDraws),
    "pgdraw: the split past a million units has PG(b, psi)'s mean and variance"
  );
  ext_rng_destroy(rng);
}

void testMeanDraw() {
  check(
    pg::meanDraw(2.0, 0x1p223) == 0x1p-223,
    "pgdraw: the mean draw is b / (2|psi|)"
  );
  check(
    pg::meanDraw(0x1p-1074, 0x1p1000) == 0x1p-1074,
    "pgdraw: the mean draw is at least 2^-1074"
  );
  check(
    pg::meanDraw(3.0, 0x1p300) == 1.5 * 0x1p-300,
    "pgdraw: the mean draw at b 3"
  );
  // b / 2 times tanh(|psi| / 2) / |psi|, which is 1/2 at a small |psi|
  const double meanOfOne[][2] = {
    {1e-90, 0.25},
    {1.0, 0.23105857863000488},
    {5.0, 0.098661429815143028},
    {50.0, 0.01}
  };
  bool isMean = true;
  for (const auto& at : meanOfOne)
    isMean =
      isMean &&
      std::fabs(pg::meanDraw(1e200, at[0]) / 1e200 / at[1] - 1.0) < 1e-15;
  check(isMean, "pgdraw: the mean draw is PG's mean at a small |psi|");
}

/// The piece of a shape: a whole number, the largest p with p e^-|psi| at most
/// kPieceSize, 1 where there is none and infinite where e^|psi| is.
void testRejectionPiece() {
  bool largest = true;
  for (double psi = pg::kRejectionAbsPsi; psi < 30.0; psi += 0.0625) {
    const double p = pg::rejectionPiece(psi), scaled = std::exp(-psi);
    largest = largest && p >= 1.0 && p == std::floor(p) &&
              p * scaled <= pg::kPieceSize * (1.0 + 1e-15) &&
              (p + 1.0) * scaled > pg::kPieceSize * (1.0 - 1e-15);
  }
  check(largest, "pgdraw: a piece is the largest whole shape within its size");
  check(
    pg::rejectionPiece(0.0) == 1.0 && pg::rejectionPiece(1.0) == 1.0 &&
      std::isinf(pg::rejectionPiece(800.0)),
    "pgdraw: a piece is at least 1, and unbounded where e^|psi| overflows"
  );
}

/// The shapes and log-odds the rejection draws take, both sides of each edge.
void testRejectionEdges() {
  const double edge = pg::kRejectionAbsPsi;
  bool inside = true, outside = true;
  for (double b : {std::nextafter(1.0, 2.0), 1.5, 2.0, 25.0, 1e6,
                   0x1p52, 0x1p900}) {
    inside = inside && pg::rejectionCostsLess(b, edge) &&
             pg::rejectionCostsLess(b, 1e10);
    outside = outside && !pg::rejectionCostsLess(b, std::nextafter(edge, 0.0));
  }
  for (double b : {0.5, 1.0})
    outside = outside && !pg::rejectionCostsLess(b, edge) &&
              !pg::rejectionCostsLess(b, 40.0);
  check(
    inside && outside,
    "pgdraw: the rejection draws take shapes over 1 from their log-odds on"
  );
}

void testSelector() {
  using pg::LatentDraw;
  const auto select = pg::selectLatentDraw;
  const double edge = pg::kRejectionAbsPsi, below = std::nextafter(edge, 0.0);
  check(
    select(2.0, kInf) == LatentDraw::nonFinite &&
      select(2.0, -kInf) == LatentDraw::nonFinite &&
      select(2.0, kNaN) == LatentDraw::nonFinite &&
      select(kInf, 1.0) == LatentDraw::nonFinite,
    "pgdraw: rule at a shape or a psi that is not finite"
  );

  // fl(b |psi|) each side of 2^222
  check(
    select(1.0, 0x1p222) == LatentDraw::mean &&
      select(1.0, -0x1p222) == LatentDraw::mean &&
      select(100.0, 0x1p216) == LatentDraw::mean &&
      select(0.5, 1e67) != LatentDraw::mean &&
      select(0.5, 1.4e67) == LatentDraw::mean &&
      select(0.5, 2e154) == LatentDraw::mean &&
      select(0.5, 1e300) == LatentDraw::mean &&
      select(0x1p-100, 1e300) == LatentDraw::mean,
    "pgdraw: rule from b |psi| = 2^222"
  );
  check(
    select(1.0, std::nextafter(0x1p222, 0.0)) == LatentDraw::split &&
      select(2.0, std::nextafter(0x1p221, 0.0)) == LatentDraw::rejection,
    "pgdraw: rule just below b |psi| = 2^222"
  );
  check(
    select(0x1p52, 0x1p170) == LatentDraw::mean &&
      select(0x1p52, 0x1p169) != LatentDraw::mean,
    "pgdraw: the mean draw's edge is the same past b 2^52"
  );

  check(
    select(2.0, edge) == LatentDraw::rejection &&
      select(2.0, -edge) == LatentDraw::rejection &&
      select(1.5, 12.0) == LatentDraw::rejection &&
      select(1e6, -12.0) == LatentDraw::rejection &&
      select(2.0, below) == LatentDraw::split &&
      select(1e6, -below) == LatentDraw::split,
    "pgdraw: rule about the rejection draws' log-odds"
  );
  check(
    select(1.0, 12.0) == LatentDraw::split &&
      select(0.5, 20.0) == LatentDraw::split &&
      select(0.5, 1.0) == LatentDraw::split &&
      select(1.0 - 0x1p-52, 1.0) == LatentDraw::split &&
      select(2.5, 1.0) == LatentDraw::split,
    "pgdraw: rule at shapes to 1, and at a fraction"
  );
}

/// drawPieces against rejection draws of the pieces' shapes made by hand from
/// the same seed, bitwise, the generator's state after included: at shapes
/// with and without a rest, on both sides of 2^52, past which the shape is
/// drawn in equal parts, and an unbounded piece.
void testPiecesComposition() {
  const double cells[][2] = {
    {2.0, 2.25},
    {2.5, 2.25},
    {7.0, 3.0},
    {300.25, 2.5},
    {std::nextafter(0x1p52, 0.0), 34.0},
    {0x1p52, 34.0},
    {0x1.8p53, 34.0},
    {0x1p55, 40.0},
    {3.5, 800.0}
  };
  bool same = true;
  for (const auto& cell : cells) {
    const double b = cell[0], absPsi = cell[1];
    ext_rng* r1 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng* r2 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng_setSeed(r1, 98u);
    ext_rng_setSeed(r2, 98u);
    pg::ExtRngWordSource w1{r1}, w2{r2};
    TallyPoll poll;
    const std::vector<double> shapes = pieceShapes(b, absPsi);
    for (int i = 0; i < 20; ++i) {
      poll = TallyPoll();
      pg::FreshDraw pieces;
      same = same &&
             pg::drawPieces(b, absPsi, r1, w1, poll, 0.0, pieces);
      double sum = 0.0;
      long tries = 0;
      for (double shape : shapes) {
        const pg::FreshDraw d =
          pg::drawRejection(shape, absPsi, r2, w2, 0.0);
        sum += d.omega;
        tries += d.tries;
      }
      same = same && sameBits(pieces.omega, sum) && pieces.tries == tries &&
             !pieces.closeCall && poll.charged == tries &&
             poll.calls == static_cast<long>(shapes.size());
    }
    same = same && sameBits(
                     ext_rng_simulateContinuousUniform(r1),
                     ext_rng_simulateContinuousUniform(r2)
                   );
    ext_rng_destroy(r1);
    ext_rng_destroy(r2);
  }
  check(
    same,
    "pgdraw: a shape in pieces is the sum of their rejection draws, bitwise, "
    "each charged its tries"
  );
}

/// drawSplit against the units and the fraction drawn by hand from the same
/// seed: bitwise, including the generator's state after.
void testSplitComposition() {
  const double shapes[] = {2.5, 0.5, 3.0, 2.0 - 0x1p-52, 1.0, 10.5};
  for (double b : shapes) {
    for (double psi : {0.0, 1.5, -3.0}) {
      ext_rng* r1 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
      ext_rng* r2 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
      ext_rng_setSeed(r1, 99u);
      ext_rng_setSeed(r2, 99u);
      pg::ExtRngWordSource w1{r1}, w2{r2};
      TallyPoll poll;
      pg::FreshDraw split;
      check(
        pg::drawSplit(b, psi, r1, w1, poll, 0.0, split),
        "pgdraw: the split draws without a stop"
      );
      const long n = static_cast<long>(std::floor(b));
      double sum = 0.0;
      for (long i = 0; i < n; ++i)
        sum += ext_rng_simulatePolyaGamma(r2, psi);
      if (b > static_cast<double>(n)) {
        const pg::FreshDraw fraction = pg::drawRejection(
          b - static_cast<double>(n),
          std::fabs(psi),
          r2,
          w2,
          0.0
        );
        sum += fraction.omega;
      }
      check(
        sameBits(split.omega, sum),
        "pgdraw: the split is floor(b) units plus the fraction, bitwise"
      );
      check(
        sameBits(
          ext_rng_simulateContinuousUniform(r1),
          ext_rng_simulateContinuousUniform(r2)
        ),
        "pgdraw: the split draws exactly the units' and the fraction's numbers"
      );
      ext_rng_destroy(r1);
      ext_rng_destroy(r2);
    }
  }
}

/// A close call ends the draw: under a widening no enclosure decides through, a
/// draw's first try is one, and it ends the split too, its units drawn. In a
/// sum of pieces under a widening some tries decide through, the draw ends at
/// the first piece that is a close call, wherever it falls, as the pieces drawn
/// by hand do.
void testCloseCallEndsDraw() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 3u);
  pg::ExtRngWordSource words{rng};
  TallyPoll poll;
  const pg::FreshDraw r = pg::drawRejection(0.5, 2.0, rng, words, 1e300);
  check(
    r.closeCall && r.tries == 1,
    "pgdraw: a try that cannot be decided is a close call"
  );
  pg::FreshDraw s;
  check(
    pg::drawSplit(2.5, 2.0, rng, words, poll, 1e300, s) && s.closeCall,
    "pgdraw: a close call in the fraction is the split's"
  );

  const double b = 9.5, absPsi = 2.25, widen = 0.02;
  const std::vector<double> shapes = pieceShapes(b, absPsi);
  ext_rng* hand = cloneRng(rng);
  pg::ExtRngWordSource handWords{hand};
  std::vector<long> endedAt(shapes.size() + 1, 0);
  bool same = true;
  for (int i = 0; i < 2000; ++i) {
    pg::FreshDraw pieces;
    pg::drawPieces(b, absPsi, rng, words, poll, widen, pieces);
    std::size_t numDrawn = 0;
    double sum = 0.0;
    for (; numDrawn < shapes.size(); ++numDrawn) {
      const pg::FreshDraw d =
        pg::drawRejection(shapes[numDrawn], absPsi, hand, handWords, widen);
      if (d.closeCall) break;
      sum += d.omega;
    }
    ++endedAt[numDrawn];
    const bool closeCall = numDrawn < shapes.size();
    same = same && pieces.closeCall == closeCall &&
           (closeCall || sameBits(pieces.omega, sum));
  }
  check(
    same && sameBits(
              ext_rng_simulateContinuousUniform(rng),
              ext_rng_simulateContinuousUniform(hand)
            ) &&
      std::all_of(
        endedAt.begin(),
        endedAt.end(),
        [](long count) { return count > 0; }
      ),
    "pgdraw: a close call in any piece ends the draw"
  );
  ext_rng_destroy(rng);
  ext_rng_destroy(hand);
}

/// Words for at most \p left calls, so a draw that would not end throws.
struct LimitedWords {
  pg::ExtRngWordSource source;
  int left;
  std::uint32_t operator()() {
    if (left-- == 0)
      throw std::runtime_error("out of words");
    return source();
  }
};

/// A proposal below the smallest double ends the draw there, on the numbers a
/// try always takes, also where the tilt at the smallest double is 0: judged
/// there, every try would be rejected and the draw would not end.
void testSmallestDraw() {
  struct Cell {
    double b, psi;
    bool levy;
  };
  const Cell cells[] = {
    {1e-170, 1e163, true},
    {1e-310, 1e300, true},
    {0x1p-1074, 1e300, true},
    {1e-200, 1e200, false}
  };
  for (const Cell& cell : cells) {
    check(
      (cell.b * cell.psi < pg::kLevyEdge) == cell.levy &&
        0.5 * cell.psi * (cell.psi * pg::kSmallestDraw) > 200.0,
      "pgdraw: the smallest draw's cells are tilted to 0 there"
    );
    ext_rng* r1 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng* r2 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng_setSeed(r1, 7u);
    ext_rng_setSeed(r2, 7u);
    LimitedWords words{{r1}, 2000};
    pg::ExtRngWordSource handWords{r2};
    bool smallest = true;
    try {
      for (int i = 0; i < 1000; ++i) {
        const pg::FreshDraw r =
          pg::drawRejection(cell.b, cell.psi, r1, words, 0.0);
        ext_rng_simulateStandardNormal(r2);
        if (!cell.levy) ext_rng_simulateContinuousUniform(r2);
        pg::drawUniformInterval(handWords);
        smallest = smallest && r.omega == pg::kSmallestDraw && r.tries == 1 &&
                   !r.closeCall;
      }
    } catch (const std::runtime_error&) {
      smallest = false;
    }
    check(
      smallest && ext_rng_simulateContinuousUniform(r1) ==
                    ext_rng_simulateContinuousUniform(r2),
      "pgdraw: a proposal that rounds to 0 ends the draw at the smallest "
      "double, after one try"
    );
    ext_rng_destroy(r1);
    ext_rng_destroy(r2);
  }
}

/// The split's charges, one a unit and then the fraction's tries, and the
/// pieces' tries piece by piece, stop the draw where the poll asks and leave
/// its result unset.
void testPoll() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 4u);
  pg::ExtRngWordSource words{rng};
  pg::FreshDraw r;
  r.omega = -7.0;
  for (long stopAt : {3, 6}) {
    TallyPoll poll;
    poll.stopAt = stopAt;
    check(
      !pg::drawSplit(5.5, 1.0, rng, words, poll, 0.0, r) &&
        poll.calls == stopAt && r.omega == -7.0,
      "pgdraw: the split stops at the unit or the fraction its poll asks at"
    );
  }
  for (long stopAt : {1, 3, 5}) {
    TallyPoll poll;
    poll.stopAt = stopAt;
    check(
      !pg::drawPieces(9.5, 2.25, rng, words, poll, 0.0, r) &&
        poll.calls == stopAt && poll.charged >= stopAt && r.omega == -7.0,
      "pgdraw: a sum of pieces stops at the piece its poll asks at"
    );
  }
  TallyPoll poll;
  check(
    pg::drawSplit(0.5, 1.0, rng, words, poll, 0.0, r) && poll.calls == 1 &&
      poll.charged == r.tries,
    "pgdraw: below shape 1 the split charges its fraction's tries alone"
  );
  TallyPoll whole;
  check(
    pg::drawSplit(1200000.0, 1.0, rng, words, whole, 0.0, r) &&
      whole.charged == 1200000,
    "pgdraw: a split of more than a million units draws every one"
  );
  ext_rng_destroy(rng);
}

} // namespace

void runPgdrawTests() {
  std::printf("pgdraw tests\n");
  testIntervalRounding();
  testUniformInterval();
  testWordSource();
  testThresholds();
  testConstants();
  testLogGamma();
  testLogG();
  testFirstValidIndex();
  testUpperEndPins();
  testProposals();
  testVerdict();
  testDecisionPins();
  testQuickVerdicts();
  testQuickDraws();
  testLevyTiltAtDraw();
  testMeanDraw();
  testRejectionPiece();
  testRejectionEdges();
  testSelector();
  testPiecesComposition();
  testSplitComposition();
  testCloseCallEndsDraw();
  testSmallestDraw();
  testPoll();
  testQuantiles();
  testLargeShapeMoments();
  testLargeSplitMoments();
}
