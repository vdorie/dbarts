// The one-row step (pgstep.hpp) and the closed-form bounds it decides on
// (pgbounds.hpp, StepBounds):
//
// - the decision on made-up enclosures: log r's ends against the uniform's
//   thresholds, each density with its sign, W's own bounds, a one-sided
//   enclosure deciding on its finite side, and an accept at the current point
//   only from f's upper and q's lower end;
// - the step's control flow on scripted levels: the level order, the bounds
//   taken once after the first undecided level, close calls, and invalid
//   draws, proposals and points;
// - the proposal: the K rule's clamp and its non-finite D, the cap where the
//   rule finds no K, and the guard;
// - the step from the proposal's own draws: decided steps and a mean that
//   matches PG(b, psi)'s;
// - the cache of log f: its key, its move to a new psi against a fresh
//   evaluation, and a chain that uses it after its first step and decides
//   as one without it;
// - level 2's node limit of 2^22, at a point it decides past 2^20;
// - the break-even region's predicate.
//
// Draws come from the suite's own generators, so it neither shifts nor is
// shifted by any other suite's.

#include "assert.hpp"
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>

#include <external/random.h>

#include <bartcore/pgbounds.hpp>
#include <bartcore/pgstep.hpp>

namespace {

namespace pg = bartcore::pgdensity;

constexpr double kInf = std::numeric_limits<double>::infinity();

template <class T, std::size_t N>
constexpr std::size_t countOf(const T (&)[N]) {
  return N;
}

pg::Interval in(double lo, double hi) { return pg::Interval{lo, hi}; }

/// The verdict on made-up enclosures, the thresholds -1 to accept and -3 to
/// reject.
void testDecide() {
  using V = pg::Verdict;
  const pg::Thresholds th{-1.0, -3.0};
  auto decide = [](const pg::StepEnclosures& e, const pg::Thresholds& t) {
    return pg::decide(e.logRatio(), t);
  };
  const pg::Interval zero = in(0.0, 0.0);
  auto with = [&](int slot, pg::Interval v) {
    pg::StepEnclosures e;
    e.fx = e.qx = e.fy = e.qy = zero;
    pg::Interval* s[4] = {&e.fy, &e.qx, &e.fx, &e.qy};
    *s[slot] = v;
    return e;
  };
  check(
    decide(with(0, in(-0.5, -0.4)), th) == V::accept &&
      decide(with(0, in(-1.5, -0.4)), th) == V::undecided &&
      decide(with(0, in(-1.0, -0.4)), th) == V::undecided,
    "pgstep: accept only when log r's lower end, rounded down, reaches "
    "the threshold"
  );
  check(
    decide(with(0, in(-4.0, -3.5)), th) == V::reject &&
      decide(with(0, in(-4.0, -2.5)), th) == V::undecided &&
      decide(with(0, in(-4.0, -3.0)), th) == V::undecided,
    "pgstep: keep only when log r's upper end, rounded up, is at most the "
    "threshold"
  );
  // log r = f(y) + q(x) - f(x) - q(y)
  check(
    decide(with(1, in(-4.0, -3.5)), th) == V::reject &&
      decide(with(2, in(3.5, 4.0)), th) == V::reject &&
      decide(with(3, in(3.5, 4.0)), th) == V::reject &&
      decide(with(2, in(0.4, 0.5)), th) == V::accept &&
      decide(with(3, in(0.4, 0.5)), th) == V::accept,
    "pgstep: log r takes f(y) and q(x) with a plus sign, f(x) and q(y) "
    "with a minus"
  );
  // at the current point an accept needs W(x)'s upper end: f's upper and q's
  // lower; a keep W(x)'s lower end: f's lower and q's upper
  pg::StepEnclosures e = with(0, zero);
  e.fx = in(-kInf, -2.0);
  e.qx = in(0.0, kInf);
  check(
    decide(e, th) == V::accept,
    "pgstep: f's upper and q's lower end at x certify an accept"
  );
  e.fx = in(5.0, kInf);
  e.qx = in(-kInf, 0.0);
  check(
    decide(e, th) == V::reject,
    "pgstep: f's lower and q's upper end at x certify a keep"
  );
  e.fx = in(5.0, kInf);
  e.qx = in(-kInf, 0.0);
  check(
    decide(e, pg::Thresholds{100.0, -100.0}) == V::undecided,
    "pgstep: f's lower and q's upper end at x never certify an accept"
  );
  e.fx = in(-kInf, -2.0);
  e.qx = in(0.0, kInf);
  check(
    decide(e, pg::Thresholds{100.0, -100.0}) == V::undecided,
    "pgstep: f's upper and q's lower end at x never certify a keep"
  );
  // W's own bounds, with no density enclosed, and their intersection
  pg::StepEnclosures w;
  w.wx = in(-0.5, 0.25);
  w.wy = in(0.0, 0.5);
  check(
    decide(w, th) == V::accept,
    "pgstep: W's own bounds decide with no density enclosed"
  );
  pg::StepEnclosures m = with(0, zero);
  m.fx = in(0.0, 10.0);
  m.wx = in(-1.0, 0.5);
  check(
    decide(m, th) == V::accept && m.weightCurrent().lo <= 0.0 &&
      m.weightCurrent().lo > -1e-300 && m.weightCurrent().hi == 0.5,
    "pgstep: W(x) is f - q met with W's bounds"
  );
  m.wx = in(20.0, 30.0);
  check(
    decide(m, th) == V::undecided,
    "pgstep: enclosures that do not meet leave the step undecided"
  );
}

/// The step on scripted levels: each level sets f(y)'s enclosure, the
/// others 0; the bounds script sets W's.
void testDecideStep() {
  struct Script {
    pg::Interval fy[pg::kNumLevels];
    pg::Interval wy = pg::interval::kWhole;
    int prepared = 0, levels = 0, bounded = 0, first = -1;
  };
  auto run =
    [](Script& sc, double y, std::uint64_t k, const pg::LevelOrder& order) {
      pg::UniformInterval U{k};
      pg::StepEnclosures enclosures;
      return pg::decideStep(
        0.25,
        y,
        U,
        order,
        enclosures,
        [&]() { ++sc.prepared; },
        [&](int l, pg::StepEnclosures& e) {
          if (sc.first < 0)
            sc.first = l;
          ++sc.levels;
          e.fy = pg::interval::meet(e.fy, sc.fy[l]);
          e.qx = e.fx = e.qy = in(0.0, 0.0);
        },
        [&](pg::StepEnclosures& e) {
          ++sc.bounded;
          e.wy = sc.wy;
        }
      );
    };
  const pg::LevelOrder up = pg::levelOrder(1.0, 1);
  const double logU = std::log(1.5 * 0x1p-53); // inside k = 1's interval
  auto set = [](Script& sc, pg::Interval v) {
    for (auto& e : sc.fy)
      e = v;
  };
  Script s1;
  set(s1, in(logU - 1e-6, logU + 1e-6));
  pg::StepResult r = run(s1, 0.75, 1, up);
  check(
    r.closeCall && !r.accepted && r.omega == 0.25 && r.level == 2 &&
      s1.prepared == 1 && s1.levels == pg::kNumLevels && s1.bounded == 1 &&
      r.bounded,
    "pgstep: log r inside the uniform's interval at every level is a "
    "close call, the bounds taken once"
  );
  Script s2;
  set(s2, in(std::log(2.5 * 0x1p-53), std::log(2.6 * 0x1p-53)));
  r = run(s2, 0.75, 1, up);
  check(
    r.accepted && r.omega == 0.75 && r.level == 0 && !r.bounded &&
      s2.bounded == 0,
    "pgstep: log r above the uniform accepts at level 0 with no bounds"
  );
  Script s3;
  set(s3, in(std::log(0.4 * 0x1p-53), std::log(0.5 * 0x1p-53)));
  r = run(s3, 0.75, 1, up);
  check(
    !r.accepted && !r.closeCall && r.omega == 0.25 && r.level == 0 &&
      s3.bounded == 0,
    "pgstep: log r below the uniform keeps x at level 0"
  );
  // the bounds decide after an undecided level 0, with no second level
  Script s4;
  set(s4, pg::interval::kWhole);
  s4.wy = in(0.0, 1.0);
  r = run(s4, 0.75, 1, up);
  check(
    r.accepted && r.bounded && r.level == 0 && s4.levels == 1,
    "pgstep: the bounds decide right after the first undecided level"
  );
  // level 2 first
  Script s5;
  set(s5, pg::interval::kWhole);
  s5.fy[2] = in(std::log(2.5 * 0x1p-53), std::log(2.6 * 0x1p-53));
  r = run(s5, 0.75, 1, pg::levelOrder(4e6, 10));
  check(
    r.accepted && r.level == 2 && s5.first == 2 && s5.levels == 1,
    "pgstep: from b K^2 = kLevelTwoFirstWork level 2 is tried first"
  );
  check(
    pg::levelOrder(std::nextafter(4e6, 0.0), 10).level[0] == 0 &&
      pg::levelOrder(1e6, 20).level[0] == 2 &&
      pg::levelOrder(1e6, 19).level[0] == 0 &&
      pg::levelOrder(1e5, 64).level[0] == 2 &&
      pg::levelOrder(1e5, 63).level[0] == 0,
    "pgstep: below b K^2 = kLevelTwoFirstWork level 0 is tried first"
  );
  // undecided levels go on, intersected
  Script s6;
  s6.fy[0] = in(-50.0, 50.0);
  s6.fy[1] = in(-60.0, std::log(0.4 * 0x1p-53));
  s6.fy[2] = in(-70.0, 70.0);
  r = run(s6, 0.75, 1, up);
  check(
    !r.accepted && !r.closeCall && r.level == 1,
    "pgstep: an undecided level goes on to the next"
  );
  // k = 0: log U- is -inf, so nothing keeps
  Script s7;
  set(s7, in(-1e300, -1e299));
  r = run(s7, 0.75, 0, up);
  check(
    r.closeCall && r.omega == 0.25,
    "pgstep: at k = 0 nothing keeps: a close call"
  );
  // a NaN or negative draw: a close call, nothing evaluated
  bool bad = true;
  for (double yb : {std::nan(""), -1.0, -kInf}) {
    Script s8;
    set(s8, in(0.0, 0.0));
    r = run(s8, yb, 12345, up);
    bad &= r.closeCall && !r.accepted && r.omega == 0.25 && s8.prepared == 0 &&
           s8.levels == 0 && s8.bounded == 0;
  }
  check(bad, "pgstep: a NaN or negative draw is a close call that keeps x");
}

/// The K rule's guess clamped before its cast and its non-finite D, the cap
/// where the rule finds no K, and the proposal's guard.
void testProposalRule() {
  // the guess exceeds the int range from about 3.5e8 at b 0.5 and 3.1e7 at
  // b 1e6; the sanitizer build reports a cast out of range
  const double huge[][2] = {{0.5, 1e9}, {0.5, 1e100}, {1e6, 1e9}, {1e6, 1e100}};
  bool none = true;
  for (const auto& c : huge)
    none &= pg::ruleK(c[0], c[1]) == -1;
  check(
    none,
    "pgstep: the K rule finds no K far past its range, with no "
    "out-of-range cast"
  );
  // at |psi| 2e9 D(psi, K) is -inf at small K (log1p(-d_1 / beta) at
  // d_1 / beta rounded to 1), which passed before
  check(
    pg::ruleK(1.0, 2e9) == -1 && !std::isfinite(pg::ruleD(2e9, 2)),
    "pgstep: a K whose D is not finite fails the rule"
  );
  // the cap only where the rule finds none
  check(
    pg::ruleK(5e10, 15.0) == 500,
    "pgstep: the rule's K at shape 5e10, past the table's shapes, is 500"
  );
  const int K4 = pg::ruleK(1.0, 1e4);
  pg::Proposal p4(1.0, 1e4);
  printf("pgstep: K at b 1, |psi| 1e4: %d\n", K4);
  check(
    K4 > pg::kCappedTerms && p4.valid() && p4.numTerms() == K4,
    "pgstep: where the rule finds a K the proposal takes it, past the cap"
  );
  pg::Proposal p6(1.0, 1e6);
  check(
    pg::ruleK(1.0, 1e6) == -1 && p6.valid() &&
      p6.numTerms() == pg::kCappedTerms,
    "pgstep: where the rule finds no K the proposal takes the cap"
  );
  // the guard: beta overflows at K 1024, b 1 between |psi| 5e107 and 7e107
  pg::Proposal pLate(1.0, 5e107), pPast(1.0, 7e107);
  check(
    pLate.valid() && !pPast.valid() && std::isnan(pPast.draw(nullptr)),
    "pgstep: a proposal whose alpha or beta is not finite is invalid"
  );
  check(
    !pg::Proposal(0.0, 1.0).valid() && !pg::Proposal(-1.0, 1.0).valid() &&
      !pg::Proposal(kInf, 1.0).valid() &&
      !pg::Proposal(std::nan(""), 1.0).valid() &&
      !pg::Proposal(1.0, kInf).valid() &&
      !pg::Proposal(1.0, std::nan("")).valid() &&
      !pg::Proposal(1.0, 1e155).valid() && !pg::Proposal(0.0, 1.0, 3).valid() &&
      !pg::Proposal(1.0, kInf, 3).valid(),
    "pgstep: a bad b, psi or psi^2 / 2 makes the proposal invalid, at a "
    "stated K too"
  );

  // an invalid proposal or point: a close call before any draw
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 7u);
  int taken = 0;
  auto words = [&]() {
    ++taken;
    return 0x80000000u;
  };
  pg::StepWorkspace ws;
  pg::TargetCache cache;
  bool kept = true;
  pg::StepResult r = pg::stepRow(pPast, 0.5, rng, words, ws, cache);
  kept &= r.closeCall && r.omega == 0.5 && !r.accepted;
  pg::Proposal ok(2.5, 1.0);
  for (double x : {0.0, -1.0, kInf, std::nan("")}) {
    r = pg::stepRow(ok, x, rng, words, ws, cache);
    kept &= r.closeCall && !r.accepted;
  }
  check(
    kept && taken == 0,
    "pgstep: an invalid proposal or a point that is not positive and "
    "finite is a close call that takes no uniform words"
  );
  ext_rng_destroy(rng);
}

/// The step from the proposal's own draws: every step decided at moderate
/// (b, psi), and the chain's mean within six standard errors (inflated for
/// the chain's correlation) of PG(b, psi)'s.
void testStep() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20261107u);
  pg::ExtRngWordSource words{rng};
  pg::StepWorkspace ws;
  pg::TargetCache cache;
  const double cases[][2] =
    {{2.5, 1.0}, {0.3, 8.0}, {200.0, 0.0}, {0.2, 0.0}, {0.2, 50.0}};
  for (const auto& c : cases) {
    const double b = c[0], psi = c[1];
    pg::Proposal prop(b, psi);
    const double mean =
      psi == 0.0 ? b / 4.0 : b * std::tanh(psi / 2.0) / (2.0 * psi);
    const double var = psi == 0.0
                         ? b / 24.0
                         : b * (std::sinh(psi) - psi) /
                             (4.0 * psi * psi * psi * std::cosh(psi / 2.0) *
                              std::cosh(psi / 2.0));
    double x = prop.draw(rng);
    const int n = 4000;
    int accepted = 0, close = 0, beyond0 = 0, bounded = 0;
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
      pg::StepResult r = pg::stepRow(prop, x, rng, words, ws, cache);
      x = r.omega;
      accepted += r.accepted;
      close += r.closeCall;
      beyond0 += r.level > 0;
      bounded += r.bounded;
      sum += x;
    }
    const double z = (sum / n - mean) / std::sqrt(4.0 * var / n);
    printf(
      "pgstep step b=%g psi=%g K=%d: %d steps, accepted %d, past level 0 %d, "
      "bounds %d, close calls %d, mean z %.2f\n",
      b,
      psi,
      prop.numTerms(),
      n,
      accepted,
      beyond0,
      bounded,
      close,
      z
    );
    char what[96];
    snprintf(
      what,
      sizeof what,
      "pgstep: the step at b=%g psi=%g has no close call",
      b,
      psi
    );
    check(close == 0, what);
    snprintf(
      what,
      sizeof what,
      "pgstep: the step's mean at b=%g psi=%g matches PG's",
      b,
      psi
    );
    check(std::fabs(z) <= 6.0, what);
  }
  ext_rng_destroy(rng);
}

/// The cache of log f at the row's point: its key, its move to a new psi
/// against a fresh evaluation there, and a chain that uses it on every step
/// after its first and decides as a chain without it does.
void testCache() {
  // the key: the point bit for bit and b; an empty entry holds nothing
  pg::TargetCache cache;
  const pg::Interval some{-1.25, -1.0};
  bool key = !cache.holds(0.5, 2.5) && cache.level() == -1;
  cache.store(0.5, 2.5, 1.0, some, 1);
  key &= cache.holds(0.5, 2.5) && cache.level() == 1 &&
         !cache.holds(std::nextafter(0.5, 1.0), 2.5) &&
         !cache.holds(0.5, std::nextafter(2.5, 3.0));
  const pg::Interval same = cache.moveTo(1.0);
  key &= same.lo <= -1.25 && same.lo > -1.25 - 1e-14 && same.hi >= -1.0 &&
         same.hi < -1.0 + 1e-14;
  cache.store(0.5, 2.5, 1.0, pg::interval::kWhole, 2);
  key &= !cache.holds(0.5, 2.5);
  check(
    key,
    "pgstep: the cache holds an entry only for its point bit for bit and its "
    "b, and empties on an enclosure that is not finite"
  );

  // the move: from psi to psi + dpsi it holds a fresh evaluation at the new
  // psi, and it is as narrow, but for the update's own error
  const double moves[][3] = {
    {1e5, 150.0, 0.1},
    {1e5, 150.0, -1.0},
    {1e5, 150.0, 5.0},
    {2.5, 1.0, 1.0},
    {2.5, 1.0, -2.0},
    {200.0, 0.0, 8.0},
    {0.2, 400.0, -100.0}
  };
  int outside = 0, wider = 0;
  double worst = 0.0;
  for (const auto& m : moves) {
    const double b = m[0], psi = m[1], psiNew = psi + m[2];
    const double sd = std::sqrt(b / 24.0);
    for (double z : {-2.0, 0.0, 3.0, 12.0}) {
      const double x = std::max(0.25 * b / std::max(1.0, psi) + z * sd, 1e-3);
      pg::TargetDensity f(b, psi), fNew(b, psiNew);
      f.prepare(x);
      fNew.prepare(x);
      const pg::Interval at =
        pg::interval::enclosure(pg::logDensity(f, pg::kNumLevels - 1));
      const pg::Interval fresh =
        pg::interval::enclosure(pg::logDensity(fNew, pg::kNumLevels - 1));
      pg::TargetCache c;
      c.store(x, b, psi, at, pg::kNumLevels - 1);
      const pg::Interval moved = c.moveTo(psiNew);
      const double mid = 0.5 * (fresh.lo + fresh.hi);
      outside += !(moved.lo <= mid && mid <= moved.hi);
      // the update's error, 2^-95 of its magnitudes, under 1e-26 of them;
      // the radius' rounding up, and four units of |log f| from the
      // conversion to doubles
      const double magnitude = std::fabs(mid) + b * (1.0 + std::fabs(m[2])) +
                               x * std::fabs(m[2] * (2.0 * psi + m[2]));
      const double width = at.hi - at.lo;
      wider += (moved.hi - moved.lo) - width >
               1e-26 * magnitude + 3e-14 * width + 1e-15 * std::fabs(mid);
      worst = std::max(worst, (moved.hi - moved.lo) / (fresh.hi - fresh.lo));
    }
  }
  printf(
    "pgstep cache: %d moves outside a fresh evaluation, %d wider than the "
    "entry by more than the update's error; widest %.3g times the fresh\n",
    outside,
    wider,
    worst
  );
  check(
    outside == 0 && wider == 0,
    "pgstep: the cache's move to a new psi holds a fresh evaluation and "
    "widens only by its own error"
  );
  pg::TargetCache far;
  far.store(1.0, 2.0, 1.0, some, 0);
  const pg::Interval past = far.moveTo(1e200);
  check(
    past.lo == -kInf && past.hi == kInf && !far.holds(1.0, 2.0),
    "pgstep: the cache moved where its terms are too large is the whole line, "
    "and empties"
  );

  // kept steps move the entry in place: 1e3 steps that keep x, each a close
  // call under a widened decision, widen it by under 2^-90 of a move's
  // magnitude each, where a rounding to double would widen it by a unit of
  // |log f|. At this x the closed-form bounds never narrow the entry, so no
  // step re-stores it.
  {
    const double b = 2.5, x = 1.0, psi0 = 1.0, psi1 = 1.1;
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng_setSeed(rng, 43u);
    pg::ExtRngWordSource words{rng};
    pg::StepWorkspace ws;
    pg::TargetCache kept;
    const int n = 1000;
    int keeps = 0, hits = 0;
    double start = 0.0;
    for (int i = 0; i <= n; ++i) {
      pg::Proposal prop(b, i % 2 == 0 ? psi0 : psi1);
      const pg::StepResult r =
        pg::stepRow(prop, x, rng, words, ws, kept, 1e300);
      if (i == 0) {
        start = kept.radius();
        continue;
      }
      keeps += r.closeCall && r.omega == x;
      hits += r.cacheHit;
    }
    pg::TargetDensity f(b, psi0);
    f.prepare(x);
    const pg::Enclosure e = pg::logDensity(f, pg::kNumLevels - 1);
    // a move's magnitude: |log f| before and after, b times the change in
    // a and both log1p terms, and the tilt
    const double magnitude =
      2.0 * (std::fabs(e.mid) + 1.0) +
      b * (0.5 * (psi1 - psi0) + 2.0 * std::log1p(std::exp(-psi0))) +
      0.5 * x * (psi1 - psi0) * (psi1 + psi0);
    const double growth = kept.radius() - start;
    printf(
      "pgstep cache kept: %d of %d steps kept x from the cache, radius %.3g "
      "to %.3g, %.3g of a move's magnitude a step\n",
      std::min(keeps, hits),
      n,
      start,
      kept.radius(),
      growth / (n * magnitude)
    );
    check(
      keeps == n && hits == n && growth > 0.0 &&
        growth < n * 0x1p-90 * magnitude,
      "pgstep: steps that keep x move the cache in place, widening it by "
      "under 2^-90 of a move's magnitude each"
    );
    // n is even, so the entry is back at psi0
    const pg::Interval back = kept.moveTo(psi0);
    check(
      back.lo <= e.mid && e.mid <= back.hi,
      "pgstep: the cache moved to a new psi and back at each of many steps "
      "still holds log f"
    );
    ext_rng_destroy(rng);
  }

  // a chain whose psi moves each step uses the cache after its first step,
  // and decides each step as a chain with no cache does, from the same
  // generators
  const double chains[][2] = {{2.5, 1.0}, {200.0, 8.0}, {0.3, 50.0}};
  for (const auto& c : chains) {
    const double b = c[0];
    ext_rng* r1 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng* r2 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng_setSeed(r1, 41u);
    ext_rng_setSeed(r2, 41u);
    pg::ExtRngWordSource w1{r1}, w2{r2};
    pg::StepWorkspace ws1, ws2;
    pg::TargetCache carried;
    double x1 = 0.25 * b, x2 = x1;
    int hits = 0, differ = 0, close = 0;
    const int n = 300;
    for (int i = 0; i < n; ++i) {
      const double psi = c[1] * (1.0 + 0.1 * std::sin(0.7 * i));
      pg::Proposal prop(b, psi);
      const pg::StepResult a = pg::stepRow(prop, x1, r1, w1, ws1, carried);
      pg::TargetCache none;
      const pg::StepResult n2 = pg::stepRow(prop, x2, r2, w2, ws2, none);
      x1 = a.omega;
      x2 = n2.omega;
      hits += a.cacheHit;
      differ += x1 != x2;
      close += a.closeCall + n2.closeCall;
    }
    printf(
      "pgstep cache chain b=%g psi~%g: %d of %d steps used the cache, %d "
      "differ from the chain without it, %d close calls\n",
      b,
      c[1],
      hits,
      n,
      differ,
      close
    );
    char what[112];
    snprintf(
      what,
      sizeof what,
      "pgstep: at b=%g the cache serves every step after the first, and the "
      "chain is the uncached one",
      b
    );
    check(hits == n - 1 && differ == 0 && close == 0, what);
    ext_rng_destroy(r1);
    ext_rng_destroy(r2);
  }
}

/// The evaluator's level 2 takes up to 2^22 nodes: at b 1e12, |psi| 150 and 20
/// terms it decides log q at the mean with about 2.4 million nodes, past the
/// 2^20 the other levels keep and past 2^21. (The rule's own K there is 12,221,
/// that many terms a node.)
void testLevelTwoLimit() {
  const double b = 1e12, psi = 150.0;
  pg::Proposal prop(b, psi, 20);
  pg::GammaSumDensity q;
  prop.density(q);
  q.prepare(b * std::tanh(0.5 * psi) / (2.0 * psi));
  pg::EvalCounts counts;
  const pg::Enclosure e = pg::logDensity(q, pg::kNumLevels - 1, &counts);
  printf(
    "pgstep level 2 at b %g psi %g K %d: log q %.9g +- %.2g from %zu nodes\n",
    b,
    psi,
    prop.numTerms(),
    e.mid,
    e.rad,
    counts.nodes
  );
  check(
    e.finite() && counts.nodes > (1u << 21) && counts.nodes <= (1u << 22),
    "pgstep: level 2 decides log q past 2^21 nodes, within 2^22"
  );
}

/// The break-even region: its edges, a timed corner, the interpolation
/// between two shapes of opposite sign, and the untimed corners.
void testRegion() {
  using pg::stepCostsLess;
  check(
    !stepCostsLess(64.0, 0.0) && !stepCostsLess(128.0, 4.0) &&
      stepCostsLess(1e3, 0.0) && stepCostsLess(1e6, 18.0) &&
      !stepCostsLess(std::nextafter(1e6, 2e6), 0.0) &&
      !stepCostsLess(1e4, 20.5) && !stepCostsLess(96.0, 16.0),
    "pgstep region: the timed corners and the edges"
  );
  // at |psi| 0 the ratio is 0.076 at 192 and -0.158 at 256: zero at
  // 192 (256 / 192)^(0.076 / 0.234)
  const double zero = 192.0 * std::pow(256.0 / 192.0, 0.076 / 0.234);
  check(
    !stepCostsLess(zero * (1.0 - 1e-9), 0.0) &&
      stepCostsLess(zero * (1.0 + 1e-9), 0.0),
    "pgstep region: interpolated in log b between two shapes"
  );
  // at b 256 the ratio is -0.146 at |psi| 8 and 0.059 at 12: zero at
  // 8 + 4 (0.146 / 0.205)
  const double edge = 8.0 + 4.0 * 0.146 / 0.205;
  check(
    stepCostsLess(256.0, edge - 1e-9) && !stepCostsLess(256.0, edge + 1e-9),
    "pgstep region: interpolated in |psi| between two values"
  );
  bool below = false;
  for (double b : {64.0, 100.0, 150.0, pg::kStepShapeFloor})
    for (double absPsi = 0.0; absPsi <= 20.0; absPsi += 0.125)
      below = below || stepCostsLess(b, absPsi);
  check(
    pg::kStepShapeFloor == 192.0 && !below && stepCostsLess(196.0, 2.0),
    "pgstep region: no row steps up to the floor, and one does just past it"
  );
  // every row outside the rejection draw's region has its four corners
  int missing = 0;
  for (int i = 0; i + 1 < pg::kNumRegionShapes; ++i) {
    const double next = pg::kRegionShapes[i + 1];
    for (int j = 0; j + 1 < pg::kNumRegionAbsPsi; ++j) {
      if (pg::kRegionAbsPsi[j] >= std::log(100.0 * next))
        break;
      for (int di = 0; di < 2; ++di)
        for (int dj = 0; dj < 2; ++dj)
          missing += std::isnan(pg::kRegionLogCostRatio[i + di][j + dj]);
    }
  }
  check(
    missing == 0,
    "pgstep region: no row the step can serve meets an untimed corner"
  );
}

} // namespace

void runPgstepTests() {
  testDecide();
  testDecideStep();
  testProposalRule();
  testStep();
  testCache();
  testLevelTwoLimit();
  testRegion();
}
