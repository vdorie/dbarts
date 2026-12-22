// The certified Polya-Gamma evaluator (pgdensity.hpp) and its double-double
// functions (ddouble.hpp) against reference tables generated in mpmath and
// Arb (pgdensity_refs.inc):
//
// - the pins: at every pin and every level the enclosure of log f, or of
//   log q at the rule's K from the sampler's own rates, contains a reference
//   independent of the evaluator, and the engine's radius is reported next to
//   Arb's;
// - the floor: per (b, psi) of the f pins, the step floor the engine's
//   largest radii over z imply, at most 2.3e-11 to shape 1e6; and at the
//   floor pins (b 1e5 to 1e6, |psi| 0 to 8, w0 on both sides of 1), at most
//   3e-12, each pin's enclosure containing its reference;
// - the second-order forms (pgsecond_refs.inc): the node exponent at nodes
//   up to and past both gates, each formed by the form its gate selects; the
//   coefficients c, ct and S_n / n; expm1(z) - z; the two truncation bounds;
//   and that logDensity takes both forms at the large-shape pins;
// - the K rule's K at every cell of the K table, and r_1 below d_1;
// - the double-double gate: each of the five functions within its stated
//   relative error bound (all at most 2^-100) over its range;
// - level 0's node count at an ordinary point, ahead of the pins it would slow;
// - the reach: log f and log q decided far into both tails past the pins;
// - the uniform's thresholds under the worst library, the non-finite rules,
//   and the pieces' bounds where the pins cannot reach (small operands, point
//   balls, the boundary images, the far tail, the words, sumsT near its
//   guard).
//
// The step on these densities is test_pgstep.cpp's.
//
// Draws come from the suite's own generator, so it neither shifts nor is
// shifted by any other suite's.

#include "assert.hpp"
#include "test_peer.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <random>
#include <utility>
#include <vector>

#include <external/random.h>

#include <bartcore/pgdensity.hpp>
#include <bartcore/pgstep.hpp>

namespace {

namespace pg = bartcore::pgdensity;
using Peer = bartcore::TestPeer;
namespace dd = bartcore::ddouble;

constexpr double kInf = std::numeric_limits<double>::infinity();

struct FPin {
  double b, psi, z, x, refHi, refLo, arbMid, arbRad;
};
struct QPin {
  double b, psi, z;
  int K;
  double x, r1, rK, alpha, beta, refHi, refLo, arbMid, arbRad;
  bool moschopoulos;
};
struct KCell {
  double b, psi;
  int K;
  double bDBelow, bDAt;
};
struct DdCase {
  double xHi, xLo, yHi, yLo;
};
struct NodeCase {
  double b, x, W0, rho, y, reHi, reLo, imHi, imLo;
  int form;
};
struct CoefCase {
  double b, x, W0, refHi, refLo;
  bool lean;
};
struct SigmaCase {
  double b, x, W0;
  double sigma[pg::kSecondNMax - 1][2];
};
struct Expm1mxCase {
  double re, im, r, reHi, reLo, imHi, imLo;
};
struct TailBoundCase {
  double r;
  int N;
  double s2, refHi, refLo;
};
struct TruncationCase {
  double m;
  int n;
  double refHi, refLo;
};

#include "pgdensity_refs.inc"
#include "pgsecond_refs.inc"

template <class T, std::size_t N>
constexpr std::size_t countOf(const T (&)[N]) {
  return N;
}

/// |ref - mid| as a double, ref a double-double: exact to rounding.
double distance(double refHi, double refLo, double mid) {
  return std::fabs((refHi - mid) + refLo);
}

/// Checks every level's enclosure (and their intersection) against the
/// reference; returns the intersection through the last level.
template <class F>
pg::Enclosure checkLevels(const F& fam, double refHi, double refLo, const char* tag, int& failed,
                          int& undecided, double& worstRatio) {
  pg::Enclosure e;
  for (int level = 0; level < pg::kNumLevels; ++level) {
    pg::Enclosure el = pg::logDensity(fam, level);
    if (!el.finite()) continue;
    double d = distance(refHi, refLo, el.mid);
    worstRatio = std::max(worstRatio, d / el.rad);
    if (!(d <= el.rad)) {
      if (failed++ < 10)
        printf("FAIL: pgdensity %s level %d: |ref - mid| %.3g > rad %.3g\n", tag, level, d, el.rad);
    }
    e = pg::intersect(e, el);
  }
  if (!e.finite()) ++undecided;
  return e;
}

/// Checks the enclosures of log f at pins[0, n) against their references
/// and Arb's; stores each pin's radius and |midpoint| through the last level.
void checkFPins(const FPin* pins, std::size_t n, const char* name, std::vector<double>& radF,
                std::vector<double>& midF) {
  int failed = 0, undecided = 0;
  double worstRatio = 0.0, worstVsArb = 0.0, maxRad = 0.0;
  const FPin* worstPin = nullptr;
  radF.assign(n, kInf);
  midF.assign(n, kInf);
  for (std::size_t i = 0; i < n; ++i) {
    const FPin& p = pins[i];
    pg::TargetDensity f(p.b, p.psi);
    f.prepare(p.x);
    char tag[96];
    snprintf(tag, sizeof tag, "f b=%g psi=%g z=%g", p.b, p.psi, p.z);
    pg::Enclosure e = checkLevels(f, p.refHi, p.refLo, tag, failed, undecided, worstRatio);
    // Arb's enclosure must overlap the engine's: both contain the value
    if (e.finite() && !(std::fabs(e.mid - p.arbMid) <= e.rad + p.arbRad)) {
      if (failed++ < 10) printf("FAIL: pgdensity %s: disjoint from Arb's enclosure\n", tag);
    }
    radF[i] = e.rad;
    midF[i] = std::fabs(e.mid);
    maxRad = std::max(maxRad, e.rad);
    if (e.finite() && e.rad / p.arbRad > worstVsArb) {
      worstVsArb = e.rad / p.arbRad;
      worstPin = &p;
    }
  }
  printf("pgdensity %s: %zu, outside %d, undecided %d, max |ref - mid| / rad %.3f, max rad %.3g, "
         "max rad / Arb's %.2f (b=%g psi=%g z=%g)\n",
         name, n, failed, undecided, worstRatio, maxRad, worstVsArb, worstPin ? worstPin->b : 0.0,
         worstPin ? worstPin->psi : 0.0, worstPin ? worstPin->z : 0.0);
  char what[160];
  snprintf(what, sizeof what, "pgdensity: every one of the %s' enclosures contains its reference at every level",
           name);
  check(failed == 0, what);
  snprintf(what, sizeof what, "pgdensity: every one of the %s is decided by the last level", name);
  check(undecided == 0, what);
}

void testFPins(std::vector<double>& radF, std::vector<double>& midF) {
  checkFPins(kFPins, countOf(kFPins), "f pins", radF, midF);
}

/// The nodes level 0 takes for log q at an ordinary point: 16. A range or step
/// gone wrong takes thousands, and would take testQPins and testFloor hours.
/// Returns whether the count is ordinary.
bool testQNodes() {
  const double b = 64.0, psi = 150.0;
  pg::Proposal prop(b, psi);
  pg::GammaSumDensity q;
  prop.density(q);
  q.prepare(b * std::tanh(0.5 * psi) / (2.0 * psi));  // the mean
  pg::EvalCounts counts;
  const pg::Enclosure e = pg::logDensity(q, 0, &counts);
  printf("pgdensity q nodes: %zu at b %g psi %g level 0\n", counts.nodes, b, psi);
  const bool ordinary = e.finite() && counts.nodes <= 64;
  check(ordinary, "pgdensity: level 0 decides log q at an ordinary point in at most 64 nodes");
  return ordinary;
}

void testQPins() {
  int failed = 0, undecided = 0, rates = 0;
  double worstRatio = 0.0, worstVsArb = 0.0, maxRad = 0.0, worstAB = 0.0;
  for (const QPin& p : kQPins) {
    pg::Proposal prop(p.b, p.psi);
    char tag[96];
    snprintf(tag, sizeof tag, "q b=%g psi=%g z=%g K=%d", p.b, p.psi, p.z, p.K);
    if (prop.numTerms() != p.K || prop.rate(0) != p.r1 || prop.rate(p.K - 1) != p.rK) {
      if (rates++ < 10)
        printf("FAIL: pgdensity %s: the proposal's K or rates differ from the table's (K %d, r1 %a, "
               "rK %a)\n",
               tag, prop.numTerms(), prop.rate(0), prop.rate(prop.numTerms() - 1));
      continue;
    }
    worstAB = std::max({worstAB, std::fabs(prop.alpha() / p.alpha - 1.0),
                        std::fabs(prop.beta() / p.beta - 1.0)});
    // the reference is at the table's (alpha, beta), formed from 40-digit
    // tail sums; the engine's own agree to about 1e-13
    std::vector<double> shapes(prop.shapes(), prop.shapes() + p.K + 1);
    std::vector<double> rs(prop.rates(), prop.rates() + p.K + 1);
    shapes[p.K] = p.alpha;
    rs[p.K] = p.beta;
    pg::GammaSumDensity q;
    q.setParameters(shapes.data(), rs.data(), shapes.size());
    q.prepare(p.x);
    pg::Enclosure e = checkLevels(q, p.refHi, p.refLo, tag, failed, undecided, worstRatio);
    if (e.finite() && !(std::fabs(e.mid - p.arbMid) <= e.rad + p.arbRad)) {
      if (failed++ < 10) printf("FAIL: pgdensity %s: disjoint from Arb's enclosure\n", tag);
    }
    maxRad = std::max(maxRad, e.rad);
    if (e.finite()) worstVsArb = std::max(worstVsArb, e.rad / p.arbRad);
  }
  printf("pgdensity q pins: %zu, outside %d, undecided %d, max |ref - mid| / rad %.3f, max rad %.3g, "
         "max rad / Arb's %.2f, alpha and beta within %.2g of the table's\n",
         countOf(kQPins), failed, undecided, worstRatio, maxRad, worstVsArb, worstAB);
  check(rates == 0, "pgdensity: the proposal's K and rates are the table's, bit for bit");
  check(worstAB <= 1e-11, "pgdensity: the proposal's alpha and beta match the table's");
  check(failed == 0, "pgdensity: every q pin's enclosure contains its reference at every level");
  check(undecided == 0, "pgdensity: every q pin is decided by the last level");
}

/// Per (b, psi) of the f pins: the largest radius of log f and of log q
/// (at the rule's K, the engine's own proposal) over z, and the step floor.
// c0's radius charges (17 + 3n) u^2 (sum + x): the quotients and products,
// one double-double addition a term and the final subtraction.
void testResidual() {
  int failed = 0;
  std::size_t largestN = 0;
  for (const QPin& p : kQPins) {
    pg::Proposal prop(p.b, p.psi);
    pg::GammaSumDensity q;
    prop.density(q);
    q.prepare(p.x);
    const std::size_t n = q.numTerms();
    double sigma = 0.0;
    for (std::size_t j = 0; j < n; ++j) sigma += prop.shapes()[j] / (prop.rates()[j] + q.saddle());
    const double need = (17.0 + 3.0 * n) * 0x1p-106 * (sigma + p.x) * (1.0 - 0x1p-40);
    if (!(q.residual().r >= need)) {
      if (failed++ < 5)
        printf("FAIL: pgdensity c0 at b=%g psi=%g z=%g: radius %.3g below %.3g\n", p.b, p.psi, p.z,
               q.residual().r, need);
    }
    largestN = std::max(largestN, n);
  }
  printf("pgdensity c0: %zu q pins, up to %zu terms, %d charged short\n", countOf(kQPins), largestN, failed);
  check(failed == 0, "pgdensity: c0's radius is at least (17 + 3n) u^2 (sum + x) at every q pin");
}

/// The step floor per (b, psi) of pins[0, n), grouped by consecutive equal
/// (b, psi), from the largest radii and midpoints of log f over the group (as
/// checkFPins stored them) and of log q at the same points; prints each and
/// returns the largest. Past 128 terms log q takes level 2 alone, whose radius is
/// no smaller than the three levels' together: levels 0 and 1 cost up to 140
/// times as much there, and testQPins holds them against references.
double pinFloors(const FPin* pins, std::size_t n, const std::vector<double>& radF,
                 const std::vector<double>& midF, int& undecided) {
  double worst = 0.0;
  printf("pgdensity floor: b psi K | max rad f (Arb's) | max rad q | floor\n");
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    double rf = 0.0, arb = 0.0, rq = 0.0, mf = 0.0, mq = 0.0;
    pg::Proposal prop(pins[i].b, pins[i].psi);
    pg::GammaSumDensity q;
    prop.density(q);
    const bool lastAlone = prop.numTerms() > 128;
    for (; j < n && pins[j].b == pins[i].b && pins[j].psi == pins[i].psi; ++j) {
      rf = std::max(rf, radF[j]);
      mf = std::max(mf, midF[j]);
      arb = std::max(arb, pins[j].arbRad);
      q.prepare(pins[j].x);
      const pg::Enclosure e = lastAlone ? pg::logDensity(q, pg::kNumLevels - 1)
                                        : pg::logDensityThrough(q, pg::kNumLevels - 1);
      if (!e.finite()) ++undecided;
      rq = std::max(rq, e.rad);
      mq = std::max(mq, std::fabs(e.mid));
    }
    double fl = pg::stepFloor(rf, rq, mf, mq);
    worst = std::max(worst, fl);
    printf("  %g %g %d | %.3g (%.3g) | %.3g | %.3g\n", pins[i].b, pins[i].psi, prop.numTerms(), rf, arb, rq, fl);
    i = j;
  }
  return worst;
}

void testFloor(const std::vector<double>& radF, const std::vector<double>& midF) {
  int undecided = 0;
  const double worst = pinFloors(kFPins, countOf(kFPins), radF, midF, undecided);
  printf("pgdensity floor: max %.3g against 2.3e-11\n", worst);
  check(undecided == 0, "pgdensity: log q decided at every f pin's point");
  check(worst <= 2.3e-11, "pgdensity: the step floor is at most 2.3e-11 at every (b, psi) of the f pins, to shape 1e6");
  // the floor's formula: the enclosure's width, the thresholds' widening and
  // the uniform's grain
  check(pg::stepFloor(0.0, 0.0, 0.0, 0.0) >= 0x1p-52 + 0x1p-50,
        "pgdensity: the floor charges the uniform's grain and the thresholds' widening");
  const double radii = 2.0 * 0x1p-40 + 2.0 * 0x1p-41;
  const double width = 2.0 * radii + 18.0 * 0x1p-53 * (2.0 * (30.0 + 20.0) + radii);
  check(pg::stepFloor(0x1p-40, 0x1p-41, 30.0, 20.0) >= width + 0x1p-52 + 0x1p-50 &&
            pg::stepFloor(0x1p-40, 0x1p-41, 30.0, 20.0) <= (width + 0x1p-52 + 0x1p-50) * (1.0 + 0x1p-40),
        "pgdensity: the floor is 2 (2 rad_f + 2 rad_q) + 18 u (2 |mid_f| + 2 |mid_q| + the radii) "
        "+ 2 u_L + 2^(1 - beta)");
}

/// At the large shapes the second-order forms keep the floor flat: past them
/// it grew as sqrt(b) (2.95e-11 at b 1e6, |psi| 0).
void testFloorPins() {
  std::vector<double> radF, midF;
  checkFPins(kFloorPins, countOf(kFloorPins), "floor pins", radF, midF);
  int undecided = 0;
  const double worst = pinFloors(kFloorPins, countOf(kFloorPins), radF, midF, undecided);
  printf("pgdensity floor pins: max floor %.3g against 3e-12\n", worst);
  check(undecided == 0, "pgdensity: log q decided at every floor pin's point");
  check(worst <= 3e-12, "pgdensity: the step floor is at most 3e-12 at every (b, psi) of the floor pins");
}

void testKTable() {
  int failed = 0;
  double worstD = 0.0;
  for (const KCell& c : kKTable) {
    int K = pg::ruleK(c.b, c.psi);
    if (K != c.K) {
      if (failed++ < 10)
        printf("FAIL: pgdensity K rule at b=%g psi=%g: %d, the table's %d (b D at K-1 %.6g, at K %.6g)\n",
               c.b, c.psi, K, c.K, c.bDBelow, c.bDAt);
    }
    worstD = std::max(worstD, std::fabs(c.b * pg::ruleD(c.psi, c.K) / c.bDAt - 1.0));
  }
  printf("pgdensity K table: %zu cells, %d differ, b D in double within %.2g of 40 digits\n",
         countOf(kKTable), failed, worstD);
  check(failed == 0, "pgdensity: the K rule's K at every cell of the K table");
}

/// r_1 below d_1 = pi^2 / 2 + psi^2 / 2, compared in double-double.
void testFirstRate() {
  const dd::DD pi{0x1.921fb54442d18p+1, 0x1.1a62633145c07p-53};
  int failed = 0;
  for (int i = 0; i <= 3000; ++i) {
    double psi = i < 1500 ? i * 0.01 : 15.0 + (i - 1500) * 0.09;
    pg::Proposal prop(1.0, psi, 1);
    dd::DD d1 = dd::add(dd::mul(dd::mul(pi, pi), 0.5), dd::mul(dd::twoProd(psi, psi), 0.5));
    dd::DD gap = dd::sub(d1, dd::fromDouble(prop.rate(0)));
    if (!(gap.hi > 0.0)) {
      if (failed++ < 5) printf("FAIL: pgdensity r_1 %a not below d_1 at psi=%g\n", prop.rate(0), psi);
    }
  }
  check(failed == 0, "pgdensity: r_1 is below d_1 at every psi tested");
}

template <class Fn>
void ddGate(const char* name, Fn fn, const DdCase* cases, std::size_t n, const double* range,
            double stated) {
  double worst = 0.0;
  int outside = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const DdCase& c = cases[i];
    double x = c.xHi + c.xLo;
    if (!(x >= range[0] && x <= range[1])) ++outside;
    dd::DD y = fn(dd::DD{c.xHi, c.xLo});
    worst = std::max(worst, dd::relativeDifference(y, dd::DD{c.yHi, c.yLo}));
  }
  // the reference's own rounding to a double-double is at most 2^-106
  printf("pgdensity dd %s: %zu cases over [%a, %a], largest relative error 2^%.2f, stated 2^%.2f, "
         "assumed 2^-100\n",
         name, n, range[0], range[1], std::log2(worst), std::log2(stated));
  char what[96];
  snprintf(what, sizeof what, "pgdensity: dd %s within its stated bound", name);
  check(outside == 0 && worst <= stated + 0x1p-106, what);
  snprintf(what, sizeof what, "pgdensity: dd %s's stated bound is at most 2^-100", name);
  check(stated <= dd::kFunctionRelErrMax && dd::kFunctionRelErrMax <= 0x1p-100, what);
}

void testDoubleDouble() {
  ddGate("exp", [](dd::DD x) { return dd::exp(x); }, kDdExp, countOf(kDdExp), kDdExpRange,
         dd::kExpRelErr);
  ddGate("log1p", [](dd::DD x) { return dd::log1p(x); }, kDdLog1p, countOf(kDdLog1p), kDdLog1pRange,
         dd::kLog1pRelErr);
  ddGate("log", [](dd::DD x) { return dd::log(x); }, kDdLog, countOf(kDdLog), kDdLogRange,
         dd::kLogRelErr);
  ddGate("sin", [](dd::DD x) { return dd::sin(x); }, kDdSin, countOf(kDdSin), kDdSinRange,
         dd::kSinRelErr);
  ddGate("sqrt", [](dd::DD x) { return dd::sqrt(x); }, kDdSqrt, countOf(kDdSqrt), kDdSqrtRange,
         dd::kSqrtRelErr);
}

/// Past the pins: log f and log q decided far into both tails, where the
/// proposal's draws at small b reach (no reference; finite and decided). Every
/// level runs, but at 1e-4 of the mean log f's level 2, which takes up to 15
/// seconds a point there, runs at two (b, psi) only: one with the older forms
/// and one with the second-order ones.
void testReach() {
  int undecided = 0, n = 0;
  for (double b : {0.2, 1.0, 16.0, 1e3, 1e5}) {
    for (double psi : {0.0, 8.0, 50.0, 150.0}) {
      pg::Proposal prop(b, psi);
      pg::TargetDensity f(b, psi);
      pg::GammaSumDensity q;
      prop.density(q);
      const double mean = psi == 0.0 ? b / 4.0 : b * std::tanh(psi / 2.0) / (2.0 * psi);
      const double sd = psi == 0.0 ? std::sqrt(b / 24.0)
                                   : std::sqrt(b * (std::sinh(psi) - psi) /
                                               (4.0 * psi * psi * psi * std::cosh(psi / 2.0) *
                                                std::cosh(psi / 2.0)));
      const double slow = mean * 1e-4;
      for (double x : {mean * 1e-6, slow, mean * 1e-2, mean + 20.0 * sd, mean + 40.0 * sd}) {
        f.prepare(x);
        q.prepare(x);
        const bool lastLevel = x != slow || (b == 1.0 && psi == 8.0) || (b == 1e5 && psi == 0.0);
        pg::Enclosure ef = pg::logDensityThrough(f, pg::kNumLevels - (lastLevel ? 1 : 2));
        pg::Enclosure eq = pg::logDensityThrough(q, pg::kNumLevels - 1);
        n += 2;
        if (!ef.finite() || !eq.finite()) {
          if (undecided++ < 10)
            printf("FAIL: pgdensity undecided at b=%g psi=%g x=%g: f %g +- %g, q %g +- %g\n", b, psi, x,
                   ef.mid, ef.rad, eq.mid, eq.rad);
        }
      }
    }
  }
  printf("pgdensity reach: %d evaluations, %d undecided\n", n, undecided);
  check(undecided == 0, "pgdensity: log f and log q decided far into both tails");
}

/// The uniform interval's 53 bits from two words.
void testUniformInterval() {
  // the interval's 53 bits are the first word's 32 and the second's top 21
  std::uint32_t seq[2] = {0xFFFFFFFFu, 0xFFFFF800u};
  int at = 0;
  auto src = [&]() { return seq[at++]; };
  pg::UniformInterval u = pg::drawUniformInterval(src);
  check(u.k == (std::uint64_t{1} << 53) - 1 && u.upper() == 1.0,
        "pgdensity: the uniform interval takes 53 bits from two words");
  // distinct words, so taking the first twice shows
  std::uint32_t seq2[2] = {0x80000000u, 0x00000800u};
  at = 0;
  auto src2 = [&]() { return seq2[at++]; };
  u = pg::drawUniformInterval(src2);
  check(u.k == ((std::uint64_t{1} << 52) | 1u) && at == 2,
        "pgdensity: the uniform interval takes both words, the first word high");
}

/// The uniform's thresholds under the worst library (A2s): for l anywhere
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
        // the step reads the thresholds: the widened logs above, the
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
  printf("pgdensity thresholds: %d bounds under the worst library, %d on the wrong side, %d too wide, "
         "worst slack %.4f (2 u_L + 2 u) |log v|; with this library %d on the wrong side\n",
         n, outside, wide, worstSlack / (2.0 * uL + 2.0 * pg::kU), ownOutside);
  check(outside == 0 && ownOutside == 0,
        "pgdensity: the uniform's log bounds hold under any library within u_L");
  check(wide == 0, "pgdensity: the uniform's log bounds are within the floor's slack");
  check(moved == 0,
        "pgdensity: the step's thresholds are the uniform's widened log bounds");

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
  printf("pgdensity thresholds: the widening checked exactly at %d bounds, %d short of u_L |l| / (1 - u_L)\n",
         nExact, short_);
  check(short_ == 0, "pgdensity: the widening covers u_L |l| / (1 - u_L), exactly in doubles");
  check(pg::UniformInterval{0}.logLowerDown() == -kInf &&
            pg::UniformInterval{(std::uint64_t{1} << 53) - 1}.logUpperUp() > 0.0,
        "pgdensity: log U- is -inf at k = 0 and log U+ above 0 at U+ = 1");
}

/// logDensity's non-finite rule, with a family whose truncation has no
/// finite bound: the far tail is infinite and the nodes past the main sum
/// are not finite, so the enclosure must be undecided.
struct TailBlindTarget : pg::TargetDensity {
  using pg::TargetDensity::TargetDensity;
  mutable bool pastSum = false;
  double farTail(double, double) const {
    pastSum = true;
    return kInf;
  }
  pg::CBall nodeExponent(double y) const {
    if (pastSum) return pg::CBall{0.0, 0.0, kInf};
    return pg::TargetDensity::nodeExponent(y);
  }
};

void testNonFinite() {
  int finiteReal = 0, finiteBlind = 0;
  for (double b : {0.5, 2.5, 30.0}) {
    for (double xm : {0.3, 1.0, 3.0}) {
      const double x = b / 4.0 * xm;
      pg::TargetDensity f(b, 1.0);
      f.prepare(x);
      TailBlindTarget t(b, 1.0);
      t.prepare(x);
      for (int l = 0; l < pg::kNumLevels; ++l) {
        finiteReal += pg::logDensity(f, l).finite();
        t.pastSum = false;
        finiteBlind += pg::logDensity(t, l).finite();
      }
    }
  }
  printf("pgdensity non-finite truncation: %d of %d real evaluations finite, %d of the blind ones\n",
         finiteReal, 9 * pg::kNumLevels, finiteBlind);
  check(finiteReal == 9 * pg::kNumLevels && finiteBlind == 0,
        "pgdensity: a truncation without a finite bound leaves the level undecided");

  pg::LogSumExpUpper a, b, c, d, e;
  a.add(1.0);
  a.add(std::nan(""));
  a.add(2.0);
  b.add(1.0);
  b.add(2.0);
  c.add(1.0);
  c.add(-kInf);
  c.add(2.0);
  d.add(1.0);
  d.add(kInf);
  check(a.value() == kInf && c.value() == b.value() && d.value() == kInf && e.value() == -kInf &&
            b.value() >= 2.0 + std::log1p(std::exp(-1.0)),
        "pgdensity: the log-sum bound is infinite with a NaN or +inf term and skips -inf");
}

/// cmul with an operand below 2^-500 (down to subnormal): the error term
/// 2.25 u |a| |b| must not underflow before the product.
void testSmallOperands() {
  std::mt19937_64 g(31);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  int outside = 0, n = 0;
  for (int i = 0; i < 4000; ++i) {
    const int ea = -975 - static_cast<int>(95.0 * U(g));  // |a| near 2^-975 to 2^-1070
    const int ep = -600 - static_cast<int>(300.0 * U(g));  // |a b| normal
    const double s = U(g) < 0.5 ? -1.0 : 1.0;
    pg::CBall a{std::ldexp(0.5 + U(g), ea), s * std::ldexp(0.5 + U(g), ea - static_cast<int>(4.0 * U(g))),
                0.0};
    pg::CBall b{std::ldexp(0.5 + U(g), ep - ea), -s * std::ldexp(0.5 + U(g), ep - ea), 0.0};
    if (i % 2) std::swap(a, b);
    pg::CBall p = pg::cmul(a, b);
    // the exact product's parts as double-doubles (the products' low parts are normal)
    dd::DD re = dd::sub(dd::twoProd(a.re, b.re), dd::twoProd(a.im, b.im));
    dd::DD im = dd::add(dd::twoProd(a.re, b.im), dd::twoProd(a.im, b.re));
    double dre = (re.hi - p.re) + re.lo, dim = (im.hi - p.im) + im.lo;
    ++n;
    if (!(std::hypot(dre, dim) <= p.r)) ++outside;
  }
  printf("pgdensity small operands: cmul %d products, %d outside\n", n, outside);
  check(outside == 0, "pgdensity: cmul's bound holds with an operand below 2^-500");

  // cdiv with a divisor below 2^-400 or above 2^400, the quotient normal:
  // the reference from operands scaled exactly to near 1
  int qOutside = 0, qn = 0;
  for (int i = 0; i < 4000; ++i) {
    const int eb = (i % 2 ? 1 : -1) * (420 + static_cast<int>(480.0 * U(g)));
    pg::CBall a{0.5 + U(g), U(g) - 0.5, 0.0};
    pg::CBall b{std::ldexp(0.5 + U(g), eb), std::ldexp(U(g) - 0.5, eb), 0.0};
    pg::CBall q = pg::cdiv(a, b);
    if (!std::isfinite(q.r)) continue;
    const double br = std::ldexp(b.re, -eb), bi = std::ldexp(b.im, -eb);
    dd::DD n2 = dd::add(dd::twoProd(br, br), dd::twoProd(bi, bi));
    dd::DD re = dd::div(dd::add(dd::twoProd(a.re, br), dd::twoProd(a.im, bi)), n2);
    dd::DD im = dd::div(dd::sub(dd::twoProd(a.im, br), dd::twoProd(a.re, bi)), n2);
    const double dre = (re.hi - std::ldexp(q.re, eb)) + re.lo, dim = (im.hi - std::ldexp(q.im, eb)) + im.lo;
    ++qn;
    if (!(std::hypot(dre, dim) <= std::ldexp(q.r, eb))) ++qOutside;
  }
  printf("pgdensity small operands: cdiv %d quotients, %d outside\n", qn, qOutside);
  check(qn > 0 && qOutside == 0, "pgdensity: cdiv's bound holds with a divisor outside [2^-400, 2^400]");
}

/// Point balls (radius 0) against double-double references: each result
/// ball holds the exact value, so the midpoint's rounding charge suffices.
void testPointBalls() {
  std::mt19937_64 g(41);
  std::uniform_real_distribution<double> U(-1.0, 1.0);
  int divOut = 0, sqrtOut = 0, n = 0;
  for (int i = 0; i < 20000; ++i) {
    const double s = std::ldexp(1.0, static_cast<int>(20.0 * U(g)));
    pg::CBall a{s * U(g), s * U(g), 0.0}, b{U(g), U(g), 0.0};
    if (!(std::fabs(b.re) + std::fabs(b.im) > 1e-3)) continue;
    ++n;
    pg::CBall q = pg::cdiv(a, b);
    dd::DD n2 = dd::add(dd::twoProd(b.re, b.re), dd::twoProd(b.im, b.im));
    dd::DD re = dd::div(dd::add(dd::twoProd(a.re, b.re), dd::twoProd(a.im, b.im)), n2);
    dd::DD im = dd::div(dd::sub(dd::twoProd(a.im, b.re), dd::twoProd(a.re, b.im)), n2);
    divOut += !(std::hypot((re.hi - q.re) + re.lo, (im.hi - q.im) + im.lo) <= q.r);
    // the square root in the closed upper half plane
    pg::CBall w{a.re, std::fabs(a.im), 0.0};
    pg::CBall r = pg::csqrtUpper(w);
    dd::DD mod = dd::sqrt(dd::add(dd::twoProd(w.re, w.re), dd::twoProd(w.im, w.im)));
    dd::DD p, t;
    if (w.re >= 0.0) {
      p = dd::sqrt(dd::mul(dd::add(mod, w.re), 0.5));
      t = dd::div(dd::DD{w.im, 0.0}, dd::mul(p, 2.0));
    } else {
      t = dd::sqrt(dd::mul(dd::sub(mod, w.re), 0.5));
      p = dd::div(dd::DD{w.im, 0.0}, dd::mul(t, 2.0));
    }
    sqrtOut += !(std::hypot((p.hi - r.re) + p.lo, (t.hi - r.im) + t.lo) <= r.r);
  }
  printf("pgdensity point balls: %d cases, cdiv %d outside, csqrt %d outside\n", n, divOut, sqrtOut);
  check(divOut == 0 && sqrtOut == 0, "pgdensity: cdiv's and csqrt's midpoint charges hold at point balls");
}

/// Past the saddle cap: log f decided far to the right, x 400 b and 1000 b,
/// where the saddle's v is capped below the closed forms' guard (log f is
/// undecided from about 1e4 in x at b <= 2, 1,422 b at b 16 and 403 b at
/// b 1e3, log f there below -4.7e4: no draw at a fixed b gets there).
void testFarRight() {
  int undecided = 0, n = 0;
  for (double b : {0.2, 1.0, 16.0}) {
    for (double psi : {0.0, 8.0}) {
      pg::TargetDensity f(b, psi);
      for (double m : {400.0, 1000.0}) {
        f.prepare(m * b);
        ++n;
        undecided += !pg::logDensityThrough(f, pg::kNumLevels - 1).finite();
      }
    }
  }
  printf("pgdensity far right: %d evaluations, %d undecided\n", n, undecided);
  check(undecided == 0, "pgdensity: log f decided past the saddle cap");
}

/// sin and cos are called only up to kTrigLimit, past which some libraries'
/// errors grow with the argument: the exponential's ball is then the disk of
/// radius e^(re + r) about 0, a cell whose upper end is past the limit leaves
/// cos^2 out, and log f is still decided at points small enough that its nodes
/// pass the limit. A phase that is not a number stays one.
void testTrigLimit() {
  const double L = pg::kTrigLimit, past = std::nextafter(L, kInf);
  // test-math-library.R checks the platform's cos and sin up to 2^16
  check(L == 0x1p16, "pgdensity: the trig limit is where the math library's references end");
  bool within = true, disk = true;
  for (double sign : {-1.0, 1.0}) {
    const pg::CBall at = pg::cexp(pg::CBall{0.5, sign * L, 1e-9});
    within = within && at.r < 1e-8 &&
             std::fabs(std::hypot(at.re, at.im) - std::exp(0.5)) < 1e-14;
    for (double im : {past, 0x1p30, 0x1p300}) {
      const pg::CBall o = pg::cexp(pg::CBall{0.5, sign * im, 0.25});
      // e^(re + r) as the product of two library exponentials, each up to u_L
      // off, so a radius with no charge for them is too small
      const double radius = std::exp(0.5) * std::exp(0.25);
      disk = disk && o.re == 0.0 && o.im == 0.0 && o.r >= radius * (1.0 + 2.0 * pg::kLibRelErr) &&
             o.r <= radius * (1.0 + 1e-12);
    }
  }
  const pg::CBall unknown = pg::cexp(pg::CBall{0.5, std::nan(""), 0.25});
  check(within, "pgdensity: the exponential calls cos and sin up to their limit");
  check(disk, "pgdensity: past it the exponential is the disk about 0, its radius charged for the library's error");
  check(!std::isfinite(unknown.re) || !std::isfinite(unknown.im) || !std::isfinite(unknown.r),
        "pgdensity: the exponential of a phase that is not a number is not finite");

  // cells about a multiple of pi, where cos^2 is near 1, on the contour line
  // at W0 = 0: b (log cosh w0 - log |cosh w|) with and without cos^2
  pg::TargetDensity f(1.0, 0.0);
  f.prepare(0.25);
  const double rho = f.rho();
  auto cellAt = [&](double y, double half) { return f.cellLogMajor(rho, y - half, y + half, pg::LineAgg{}); };
  auto cell = [&](double k) { return cellAt(k * pg::kPi, 0.05); };
  const double k = std::ceil(L / pg::kPi);
  const double without = -std::log(std::sinh(rho)), with = -std::log(std::cosh(rho));
  check(std::fabs(cell(k - 1.0) - with) < 1e-2 && std::fabs(cell(k + 1.0) - without) < 1e-2,
        "pgdensity: a cell's bound uses cos^2 up to the limit, and not past it");
  // cos^2 is 0.52 at the limit, so using it here would show
  check(std::fabs(cellAt(L, 0.01) - without) < 1e-2,
        "pgdensity: a cell with the limit inside it leaves cos^2 out");

  int undecided = 0;
  double nodes = kInf;
  for (double b : {1.5, 65.0, 1e3}) {
    f.setParameters(b, 0.0);
    f.prepare(1e-11);
    for (int level = 0; level < pg::kNumLevels; ++level) {
      pg::EvalCounts counts;
      undecided += !pg::logDensity(f, level, &counts).finite();
      nodes = std::min(nodes, static_cast<double>(counts.nodes) * counts.h);
    }
  }
  printf("pgdensity trig limit: the last node at y %.3g or past, %d of 9 undecided\n", nodes, undecided);
  check(undecided == 0 && nodes > L, "pgdensity: log f decided where its nodes pass the limit");
}

/// The input's radius carried through: images of points on the input disk's
/// boundary lie in the output ball.
void testBoundary() {
  std::mt19937_64 g(23);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  auto probe = [&](const char* name, auto f, double lo, double hi) {
    int miss = 0;
    for (int i = 0; i < 2000; ++i) {
      double a = lo + (hi - lo) * U(g), b = lo + (hi - lo) * U(g);
      double r = 1e-6 * (std::fabs(a) + std::fabs(b));
      pg::CBall o = f(pg::CBall{a, b, r});
      if (!std::isfinite(o.r)) continue;
      for (int k = 0; k < 16; ++k) {
        double t = 2.0 * pg::kPi * k / 16.0;
        pg::CBall q = f(pg::CBall{a + r * std::cos(t), b + r * std::sin(t), 0.0});
        if (std::hypot(q.re - o.re, q.im - o.im) > o.r + 1e-13 * std::hypot(o.re, o.im)) {
          ++miss;
          break;
        }
      }
    }
    printf("pgdensity boundary: %-6s %d of 2000 balls miss a boundary image\n", name, miss);
    char what[96];
    snprintf(what, sizeof what, "pgdensity: %s carries its input's radius", name);
    check(miss == 0, what);
  };
  probe("l1pm", [](pg::CBall z) { return pg::clog1pMinus(z); }, -0.17, 0.17);
  probe("l1pm+", [](pg::CBall z) { return pg::clog1pMinus(z); }, -0.6, 0.6);
  probe("expm1", [](pg::CBall z) { return pg::cexpm1(z); }, -0.3, 0.3);
  probe("exp", [](pg::CBall z) { return pg::cexp(z); }, -5.0, 5.0);
  probe("log1p", [](pg::CBall z) { return pg::clog1p(z); }, -0.5, 2.0);
  probe("sqrt", [](pg::CBall z) { return pg::csqrtUpper(pg::CBall{z.re, z.im + 10.0, z.r}); }, -3.0, 3.0);
  probe("mul", [](pg::CBall z) { return pg::cmul(z, pg::CBall{0.7, -1.3, 1e-7}); }, -3.0, 3.0);
  probe("div", [](pg::CBall z) { return pg::cdiv(pg::CBall{1.1, 0.4, 1e-7}, z); }, 0.5, 3.0);
}

/// q's dyadic far tail at least the explicit node sum sum_{k h >= y0} |G(k h)|.
void testFarTail() {
  double worst = kInf;
  int n = 0, below = 0;
  for (double b : {0.2, 2.5, 1e3}) {
    for (double psi : {8.0, 50.0, 150.0}) {
      for (double zs : {-3.0, 0.5, 12.0}) {
        pg::Proposal prop(b, psi);
        pg::GammaSumDensity q;
        prop.density(q);
        const double A = 0.5 * psi, mean = b / (2.0 * psi) * std::tanh(A);
        const double sd = std::sqrt(b / (4.0 * psi * psi * psi) * (std::sinh(psi) - psi) /
                                    (std::cosh(A) * std::cosh(A)));
        double x = mean + zs * sd;
        if (!(x > 0.0)) x = mean / 20.0;
        q.prepare(x);
        pg::EvalCounts c;
        pg::logDensity(q, 0, &c);
        const double h = c.h, rho = q.rho();
        if (!(h > 0.0)) continue;
        const double yW = 0.5 * (-rho + std::sqrt(rho * rho + 1.0 / x));
        for (double m : {1.0, 2.0, 8.0}) {
          const double y0 = std::max(yW * m, h);
          const long k0 = static_cast<long>(std::ceil(y0 / h));
          double s = 0.0;
          for (long k = k0; k < k0 + 4000000; ++k) {
            const double y = k * h;
            pg::CBall E = q.nodeExponent(y);
            double t = std::exp(E.re) * std::hypot(rho, y);
            s += t;
            if (t < 1e-30 * s && k > k0 + 100) break;
            if (!(s > 0.0) && E.re < -800.0) break;
          }
          if (!(s > 0.0)) continue;
          const double ft = q.farTail(k0 * h, h);
          ++n;
          worst = std::min(worst, ft / s);
          below += !(ft >= s);
        }
      }
    }
  }
  printf("pgdensity far tail: %d cases, %d below the node sum, smallest far tail / node sum %.4g\n", n,
         below, worst);
  check(n > 0 && below == 0, "pgdensity: q's far tail is at least the explicit node sum");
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
  check(differ == 0, "pgdensity: the word source's words are the Mersenne Twister's uniforms' bits");
}

/// sumsT near its guard against a double-double reference: accepted where
/// pi/2 - sqrt(-W) > 2^-11 and not below, within kTRelErr where accepted.
void testSumsT() {
  std::mt19937_64 g(11);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  int n = 0, accepted = 0, wrongGuard = 0, outside = 0;
  double worst = 0.0;
  for (int i = 0; i < 20000; ++i) {
    const double gap = std::ldexp(1.0, -21) * std::pow(2.0, 20.0 * U(g));  // 2^-21 to 2^-1
    const double v0 = 0.5 * pg::kPi - gap;
    const double W = -(v0 * v0);
    double t1, t2;
    const bool ok = pg::sumsT(W, t1, t2);
    const dd::DD v = dd::sqrt(dd::DD{-W, 0.0});
    const dd::DD gp = dd::sub(dd::kPiOver2, v);
    if (!(gp.hi > 0.0)) continue;
    ++n;
    if (gp.hi > 0x1p-11 * (1.0 + 0x1p-30) && !ok) ++wrongGuard;
    if (gp.hi < 0x1p-11 * (1.0 - 0x1p-30) && ok) ++wrongGuard;
    if (!ok) continue;
    ++accepted;
    const dd::DD sn = dd::sin(v), cs = dd::sin(gp);
    const dd::DD tn = dd::div(sn, cs);
    const dd::DD T1 = dd::div(tn, dd::mul(v, 2.0));
    const dd::DD T2 = dd::div(dd::sub(dd::div(v, dd::mul(cs, cs)), tn), dd::mul(dd::mul(v, 4.0), -W));
    const double e = std::max(std::fabs(dd::toDouble(dd::sub(dd::DD{t1, 0.0}, T1)) / T1.hi),
                              std::fabs(dd::toDouble(dd::sub(dd::DD{t2, 0.0}, T2)) / T2.hi));
    worst = std::max(worst, e);
    outside += !(e <= pg::kTRelErr);
  }
  printf("pgdensity sumsT near the guard: %d W, %d accepted, %d on the wrong side of the guard, "
         "%d outside, worst %.3g of kTRelErr\n",
         n, accepted, wrongGuard, outside, worst / pg::kTRelErr);
  check(wrongGuard == 0 && outside == 0 && accepted > 0,
        "pgdensity: sumsT is within kTRelErr where its guard accepts W");
}


/// The complex distance from a ball's midpoint to a reference given as
/// double-doubles.
double complexDistance(const pg::CBall& e, double reHi, double reLo, double imHi, double imLo) {
  return std::hypot((reHi - e.re) + reLo, (imHi - e.im) + imLo);
}

/// The form a node of the table takes at shape \p b: the table's form from
/// kSecondOrderMinShape, and below it the older form of the same path.
int shippedForm(double b, int tableForm) {
  if (b >= pg::kSecondOrderMinShape) return tableForm;
  if (tableForm == static_cast<int>(pg::NodeForm::kSecondOrder)) return static_cast<int>(pg::NodeForm::kDirect);
  if (tableForm == static_cast<int>(pg::NodeForm::kLeanSecondOrder)) return static_cast<int>(pg::NodeForm::kLean);
  return tableForm;
}

/// The node exponent at nodes up to and past both gates against references
/// that take the branch continuous from y = 0; each node must take the form
/// its gate selects, the older forms below kSecondOrderMinShape.
void testSecondOrderNodes() {
  int wrongSaddle = 0, outside = 0, wrongForm = 0;
  int forms[4] = {0, 0, 0, 0};
  double worst = 0.0;
  for (const NodeCase& c : kNodeCases) {
    pg::TargetDensity f(c.b, 0.0);
    f.prepare(c.x);
    if (f.w0Squared() != c.W0 || f.rho() != c.rho) {
      if (wrongSaddle++ < 5)
        printf("FAIL: pgdensity node b=%g x=%a: W0 %a rho %a, the table's %a %a\n", c.b, c.x, f.w0Squared(), f.rho(),
               c.W0, c.rho);
      continue;
    }
    pg::NodeForm form;
    const pg::CBall E = Peer::nodeExponent(f, c.y, form);
    ++forms[static_cast<int>(form)];
    const int expected = shippedForm(c.b, c.form);
    if (static_cast<int>(form) != expected && wrongForm++ < 5)
      printf("FAIL: pgdensity node b=%g W0=%g y=%g: form %d, expected %d\n", c.b, c.W0, c.y, static_cast<int>(form),
             expected);
    const double d = complexDistance(E, c.reHi, c.reLo, c.imHi, c.imLo);
    worst = std::max(worst, d / E.r);
    if (!(d <= E.r) && outside++ < 10)
      printf("FAIL: pgdensity node b=%g W0=%g y=%g form %d: |ref - mid| %.3g > rad %.3g\n", c.b, c.W0, c.y,
             static_cast<int>(form), d, E.r);
  }
  printf("pgdensity second-order nodes: %zu (second-order %d, lean second-order %d, lean %d, direct %d), outside %d, "
         "max |ref - mid| / rad %.3f\n",
         countOf(kNodeCases), forms[0], forms[1], forms[2], forms[3], outside, worst);
  check(wrongSaddle == 0, "pgdensity: the node cases put the engine's saddle and contour where the table has them");
  check(outside == 0, "pgdensity: every node exponent's ball contains its reference, up to and past both gates");
  check(wrongForm == 0 && forms[0] > 0 && forms[1] > 0 && forms[2] > 0 && forms[3] > 0,
        "pgdensity: each node takes the form its gate selects, and every form is taken");
}

/// The second-order forms' coefficients against references: c and ct over the
/// saddle's range (the v cap, w0 past 325), S_n / n, and expm1(z) - z on
/// |z| <= 1/2. The coefficients are formed at every listed shape, below
/// kSecondOrderMinShape too, as their enclosures hold at any shape.
void testSecondOrderCoefficients() {
  int wrongSaddle = 0, unformed = 0, outside = 0;
  double worst = 0.0;
  for (const CoefCase& c : kCoefCases) {
    pg::TargetDensity f(c.b, 0.0);
    f.prepare(c.x);
    Peer::prepareSecondOrderAnyShape(f);
    if (f.w0Squared() != c.W0) {
      ++wrongSaddle;
      continue;
    }
    const bool second = Peer::secondOrder(f), leanSecond = Peer::leanSecondOrder(f);
    if (c.lean ? !leanSecond || second : !second || leanSecond) {
      ++unformed;
      continue;
    }
    const pg::RBall k = c.lean ? Peer::leanSecondOrderSlope(f) : Peer::secondOrderSlope(f);
    const double d = distance(c.refHi, c.refLo, k.m);
    worst = std::max(worst, d / k.r);
    if (!(d <= k.r) && outside++ < 10)
      printf("FAIL: pgdensity %s b=%g W0=%g: |ref - mid| %.3g > rad %.3g\n", c.lean ? "ct" : "c", c.b, c.W0, d, k.r);
  }
  printf("pgdensity second-order slopes: %zu, outside %d, max |ref - mid| / rad %.3f\n", countOf(kCoefCases), outside,
         worst);
  check(wrongSaddle == 0 && unformed == 0,
        "pgdensity: the coefficient cases put the saddle where the table has it, and form the coefficient there");
  check(outside == 0, "pgdensity: c = 2 x - b T1(W0) and ct = 4 x w0 - b tanh w0 are inside their balls");

  int sigmaOutside = 0;
  worst = 0.0;
  for (const SigmaCase& c : kSigmaCases) {
    pg::TargetDensity f(c.b, 0.0);
    f.prepare(c.x);
    Peer::prepareSecondOrderAnyShape(f);
    if (f.w0Squared() != c.W0 || !Peer::secondOrder(f)) {
      ++sigmaOutside;
      continue;
    }
    for (int n = 2; n <= pg::kSecondNMax; ++n) {
      const pg::RBall s = Peer::secondOrderCoefficient(f, n);
      const double d = distance(c.sigma[n - 2][0], c.sigma[n - 2][1], s.m);
      worst = std::max(worst, d / s.r);
      if (!(d <= s.r) && sigmaOutside++ < 10)
        printf("FAIL: pgdensity S_n / n W0=%g n=%d: |ref - mid| %.3g > rad %.3g\n", c.W0, n, d, s.r);
    }
  }
  printf("pgdensity S_n / n: %zu points by n 2..%d, outside %d, max |ref - mid| / rad %.3f\n", countOf(kSigmaCases),
         pg::kSecondNMax, sigmaOutside, worst);
  check(sigmaOutside == 0, "pgdensity: every S_n / n is inside its ball");

  int gOutside = 0, atHalf = 0;
  worst = 0.0;
  for (const Expm1mxCase& c : kExpm1mxCases) {
    const pg::CBall g = pg::cexpm1mx(pg::CBall{c.re, c.im, c.r});
    atHalf += pg::modUp(c.re, c.im) + c.r == 0.5;
    const double d = complexDistance(g, c.reHi, c.reLo, c.imHi, c.imLo);
    worst = std::max(worst, d / g.r);
    if (!(d <= g.r) && gOutside++ < 10)
      printf("FAIL: pgdensity expm1mx z=(%a, %a) r=%a: |ref - mid| %.3g > rad %.3g\n", c.re, c.im, c.r, d, g.r);
  }
  printf("pgdensity expm1(z) - z: %zu points (%d at m = 1/2), outside %d, max |ref - mid| / rad %.3f\n",
         countOf(kExpm1mxCases), atHalf, gOutside, worst);
  check(gOutside == 0 && atHalf > 0, "pgdensity: expm1(z) - z is inside its ball on |z| <= 1/2, m = 1/2 included");
}

/// The two truncation bounds at listed arguments, r = 1/8 and m = 1/2
/// among them: each at least its lemma's value and within 2^-40 of it.
void testSecondOrderBounds() {
  auto bounds = [](double v, double refHi, double refLo) {
    return (v - refHi) >= refLo && v <= (refHi + refLo) * (1.0 + 0x1p-40);
  };
  int tailWrong = 0, truncWrong = 0, atEighth = 0, atHalf = 0;
  for (const TailBoundCase& t : kTailBoundCases) {
    atEighth += t.r == 0.125;
    if (!bounds(pg::secondOrderTailBound(t.r, t.N, t.s2), t.refHi, t.refLo) && tailWrong++ < 5)
      printf("FAIL: pgdensity tail bound r=%g N=%d: %.17g against %.17g\n", t.r, t.N,
             pg::secondOrderTailBound(t.r, t.N, t.s2), t.refHi);
  }
  for (const TruncationCase& t : kTruncationCases) {
    atHalf += t.m == 0.5;
    if (!bounds(pg::expm1mxTruncation(t.m, t.n), t.refHi, t.refLo) && truncWrong++ < 5)
      printf("FAIL: pgdensity expm1mx truncation m=%g n=%d: %.17g against %.17g\n", t.m, t.n,
             pg::expm1mxTruncation(t.m, t.n), t.refHi);
  }
  check(tailWrong == 0 && atEighth > 0,
        "pgdensity: secondOrderTailBound is s2 r^(N-1) / ((N + 1) (1 - r)) or just above it, r = 1/8 included");
  check(truncWrong == 0 && atHalf > 0,
        "pgdensity: expm1mxTruncation is m^(n+2) / ((n + 2)! (1 - m / (n + 3))) or just above it, m = 1/2 included");
}

/// A target that counts the forms of the nodes logDensity forms.
struct FormCountingTarget : pg::TargetDensity {
  using pg::TargetDensity::TargetDensity;
  mutable int counts[4] = {0, 0, 0, 0};
  pg::CBall nodeExponent(double y) const {
    pg::NodeForm form;
    const pg::CBall e = Peer::nodeExponent(*this, y, form);
    ++counts[static_cast<int>(form)];
    return e;
  }
};

/// At the b = 1e6 floor pins at the mean, logDensity takes the second-order
/// form at |psi| 0 (W0 = 0) and the lean second-order form at |psi| 2.01
/// (w0 1.005), and a node just past each gate takes the old form.
void testSecondOrderForms() {
  const FPin* atZero = nullptr;
  const FPin* atLean = nullptr;
  for (const FPin& p : kFloorPins) {
    if (p.b != 1e6 || p.z != 0.0) continue;
    if (p.psi == 0.0) atZero = &p;
    if (p.psi == 2.01) atLean = &p;
  }
  if (atZero == nullptr || atLean == nullptr) {
    check(false, "pgdensity: the floor pins hold b 1e6 at |psi| 0 and 2.01");
    return;
  }
  FormCountingTarget zero(atZero->b, atZero->psi), lean(atLean->b, atLean->psi);
  zero.prepare(atZero->x);
  lean.prepare(atLean->x);
  for (int level = 0; level < pg::kNumLevels; ++level) {
    pg::logDensity(zero, level);
    pg::logDensity(lean, level);
  }
  printf("pgdensity forms at b 1e6: |psi| 0 second-order %d, direct %d; |psi| 2.01 lean second-order %d, lean %d\n",
         zero.counts[0], zero.counts[3], lean.counts[1], lean.counts[2]);
  check(zero.counts[0] > 0 && zero.counts[1] == 0 && zero.counts[2] == 0,
        "pgdensity: logDensity takes the second-order form at b 1e6, |psi| 0");
  check(lean.counts[1] > 0 && lean.counts[0] == 0 && lean.counts[3] == 0,
        "pgdensity: logDensity takes the lean second-order form at b 1e6, |psi| 2.01");

  // just past the second-order gate: |Delta| = 1.05 a_2 / 8
  const double rho = zero.rho();
  const double F = 1.05 * pg::kSecondTheta * (pg::kC2Lo + zero.w0Squared());
  const double yFar = std::sqrt(0.5 * (-4.0 * rho * rho + std::sqrt(16.0 * rho * rho * rho * rho + 4.0 * F * F)));
  pg::NodeForm farZero, farLean;
  Peer::nodeExponent(zero, yFar, farZero);
  // past the lean second-order gate: |delta| about 1/2, delta = Delta / (w + w0)
  const double rl = lean.rho(), W0 = lean.w0Squared(), w0 = std::sqrt(W0);
  auto deltaMod = [&](double y) {
    const std::complex<double> D(-y * y, 2.0 * rl * y);
    return std::abs(D / (std::sqrt(W0 + D) + w0));
  };
  double lo = 0.0, hi = 1.0;
  while (deltaMod(hi) < 0.5) hi *= 2.0;
  for (int i = 0; i < 60; ++i) (deltaMod(0.5 * (lo + hi)) < 0.5 ? lo : hi) = 0.5 * (lo + hi);
  Peer::nodeExponent(lean, lo, farLean);
  check(farZero == pg::NodeForm::kDirect && farLean == pg::NodeForm::kLean,
        "pgdensity: nodes past the gates (|Delta| = 1.05 a_2 / 8, |delta| = 1/2) take the old forms");
}

/// The second-order forms serve shapes from kSecondOrderMinShape: just below
/// it, at |psi| 0 and at a |psi| on the lean path, prepare forms neither
/// form's coefficients and a node by the saddle takes the older form; at it,
/// the second-order form or the lean one.
void testSecondOrderShapeGate() {
  const double below = std::nextafter(pg::kSecondOrderMinShape, 0.0), at = pg::kSecondOrderMinShape;
  check(at == 1e5, "pgdensity: the second-order forms serve shapes from 1e5");
  struct Side {
    double b, psi;
    bool second, leanSecond;
    pg::NodeForm form;
  };
  const Side sides[] = {
    {below, 0.0, false, false, pg::NodeForm::kDirect},
    {at, 0.0, true, false, pg::NodeForm::kSecondOrder},
    {below, 2.01, false, false, pg::NodeForm::kLean},
    {at, 2.01, false, true, pg::NodeForm::kLeanSecondOrder},
  };
  int wrong = 0;
  for (const Side& s : sides) {
    const double mean = s.psi == 0.0 ? s.b / 4.0 : s.b * std::tanh(s.psi / 2.0) / (2.0 * s.psi);
    pg::TargetDensity f(s.b, s.psi);
    f.prepare(mean);
    pg::NodeForm form;
    Peer::nodeExponent(f, 1e-3, form);
    const bool met =
      Peer::secondOrder(f) == s.second && Peer::leanSecondOrder(f) == s.leanSecond && form == s.form;
    if (!met && wrong++ < 4)
      printf("FAIL: pgdensity shape gate b=%a psi=%g: second %d lean second %d form %d\n", s.b, s.psi,
             Peer::secondOrder(f), Peer::leanSecondOrder(f), static_cast<int>(form));
  }
  check(wrong == 0,
        "pgdensity: below shape 1e5 the older forms serve the saddle's nodes, from 1e5 the second-order forms");

  // just below the gate the older forms' floor is at its largest; it must
  // stay under the gate's 2.3e-11, read from the radii through every level
  std::vector<FPin> pins;
  std::vector<double> radF, midF;
  for (double psi : {0.0, 2.01, 8.0})
    for (double z : {-8.0, -3.0, 0.0, 3.0, 8.0}) {
      const double mean = psi == 0.0 ? below / 4.0 : below * std::tanh(psi / 2.0) / (2.0 * psi);
      const double sd = psi == 0.0 ? std::sqrt(below / 24.0)
                                   : std::sqrt(below * (std::sinh(psi) - psi) /
                                               (4.0 * psi * psi * psi * std::cosh(psi / 2.0) * std::cosh(psi / 2.0)));
      const double x = mean + z * sd;
      pins.push_back(FPin{below, psi, z, x, 0.0, 0.0, 0.0, 0.0});
      pg::TargetDensity f(below, psi);
      f.prepare(x);
      pg::Enclosure e;
      for (int level = 0; level < pg::kNumLevels; ++level) e = pg::intersect(e, pg::logDensity(f, level));
      radF.push_back(e.finite() ? e.rad : kInf);
      midF.push_back(e.finite() ? std::fabs(e.mid) : kInf);
    }
  int undecided = 0;
  const double worst = pinFloors(pins.data(), pins.size(), radF, midF, undecided);
  printf("pgdensity floor just below shape 1e5, older forms: max %.3g against 2.3e-11\n", worst);
  check(undecided == 0 && worst <= 2.3e-11,
        "pgdensity: just below shape 1e5 the older forms hold the step floor under 2.3e-11");
}

}  // namespace

void runPgdensityTests() {
  std::vector<double> radF, midF;
  testDoubleDouble();
  testKTable();
  testFirstRate();
  testFPins(radF, midF);
  if (!testQNodes()) return;  // the rest would take hours
  testQPins();
  testResidual();
  testFloor(radF, midF);
  testFloorPins();
  testSecondOrderNodes();
  testSecondOrderCoefficients();
  testSecondOrderBounds();
  testSecondOrderForms();
  testSecondOrderShapeGate();
  testReach();
  testUniformInterval();
  testThresholds();
  testNonFinite();
  testSmallOperands();
  testPointBalls();
  testFarRight();
  testTrigLimit();
  testBoundary();
  testFarTail();
  testWordSource();
  testSumsT();
}
