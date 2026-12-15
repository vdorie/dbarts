// Times the Polya-Gamma step's break-even region against today's exact sum of
// b PG(1, psi) draws (ext_rng_simulatePolyaGamma), in one process on one
// core: per cell (b, |psi|) of the grid, c_R, the mean time per step of a
// running chain of steps with the row's cache, started from an exact draw
// and past a burn-in, so it carries the stationary mix of accepts, keeps,
// cache hits and levels; beside it the chain's acceptance, the step's cost
// from fixed points x = E + z sd, z in {-3, 0, 3}, with an empty cache, and
// the cost of a row's first step after a sum draw; then c_S, the sum's cost,
// and log(c_R / c_S).
//
// The grid: b in {64, 96, 128, 192, 256, 384, 512, 768, 1e3, 2e3, 5e3, 1e4,
// 2e4, 5e4, 1e5, 2e5, 5e5, 1e6}; |psi| in {0, 2, 4, 8, 12, 16, 18, 20}, at
// each b the values below log(100 b') for b' the next shape on the grid (b
// itself at the last), above which the rejection draw of region (I) serves
// every row up to b', and the first at or above it, so that every row the
// step can serve has its four corners (20 only from b 5e5, log(100 b) being
// 18.4 at 1e6). Then the table of log(c_R / c_S) as
// the step's region reads it, and the time to decide log f and log q at the
// mean with the evaluator's levels in the order 0, 1, 2 and 2, 0, 1, by the
// proposal's K, which sets the K from which the step tries level 2 first.
//
// Usage: ./pg_region [seconds per measurement, default 0.5] [levels]; with
// levels, only the level order's times, on a finer grid.
// Build: make pg_region (after an in-place package build).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include <external/random.h>

#include <bartcore/pgbounds.hpp>
#include <bartcore/pgdensity.hpp>
#include <bartcore/pgstep.hpp>

namespace pg = bartcore::pgdensity;

namespace {

double now() {
  return std::chrono::duration<double>(
           std::chrono::steady_clock::now().time_since_epoch()
  )
    .count();
}

double pgMean(double b, double psi) {
  return psi == 0.0 ? b / 4.0 : b * std::tanh(psi / 2.0) / (2.0 * psi);
}

double pgSd(double b, double psi) {
  if (psi == 0.0)
    return std::sqrt(b / 24.0);
  const double c = std::cosh(psi / 2.0);
  return std::sqrt(
    b * (std::sinh(psi) - psi) / (4.0 * psi * psi * psi * c * c)
  );
}

volatile double sink = 0.0;

/// Mean seconds per call of fn, repeated until budget seconds pass (at least
/// 3 calls), the best of three such runs.
template <class Fn>
double timeIt(Fn fn, double budget) {
  double best = 1e300;
  for (int rep = 0; rep < 3; ++rep) {
    long n = 0;
    double t0 = now(), t = t0;
    while (n < 3 || t - t0 < budget / 3.0) {
      fn();
      ++n;
      if ((n & 7) == 0 || n < 8)
        t = now();
    }
    t = now();
    best = std::min(best, (t - t0) / n);
  }
  return best;
}

/// An exact draw of PG(b, psi) at whole b, the sum's.
double sumDraw(double b, double psi, ext_rng* rng) {
  const long n = static_cast<long>(b);
  double s = 0.0;
  for (long k = 0; k < n; ++k)
    s += ext_rng_simulatePolyaGamma(rng, psi);
  return s;
}

/// Seconds to enclose log f and log q at x through the levels in order until
/// both are finite, each level's enclosure met with the last, as the step
/// meets them.
double levelsUntilDecided(
  const pg::Proposal& prop, double x, const int (&order)[pg::kNumLevels],
  double budget
) {
  pg::TargetDensity f(prop.shape(), prop.psi());
  pg::GammaSumDensity q;
  prop.density(q);
  return timeIt(
    [&] {
      f.prepare(x);
      q.prepare(x);
      pg::Enclosure ef, eq;
      for (int level : order) {
        if (!ef.finite())
          ef = pg::logDensity(f, level);
        if (!eq.finite())
          eq = pg::logDensity(q, level);
        if (ef.finite() && eq.finite())
          break;
      }
      sink = sink + ef.mid + eq.mid;
    },
    budget
  );
}

} // namespace

int main(int argc, char** argv) {
  const double budget = argc > 1 ? std::atof(argv[1]) : 0.5;
  const bool levelsOnly = argc > 2 && std::string(argv[2]) == "levels";
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20261215u);
  pg::ExtRngWordSource words{rng};
  pg::StepWorkspace ws;

  const std::vector<double> bs = {64,  96,  128, 192, 256, 384,
                                  512, 768, 1e3, 2e3, 5e3, 1e4,
                                  2e4, 5e4, 1e5, 2e5, 5e5, 1e6};
  const std::vector<double> psis = {0.0, 2.0, 4.0, 8.0, 12.0, 16.0, 18.0, 20.0};
  const double zs[] = {-3.0, 0.0, 3.0};
  const int burnIn = 20;

  std::printf("# seconds per measurement %g; times in us per row step\n", budget);
  std::printf(
    "# psi b K | c_R | acceptance | z -3, 0, 3 (empty cache) | first step | "
    "c_S | log(c_R / c_S) | close calls\n"
  );
  std::vector<double> table(bs.size() * psis.size(), NAN);
  for (std::size_t i = 0; i < bs.size() && !levelsOnly; ++i) {
    const double b = bs[i];
    // the next shape's bound, so that a row between the two shapes has its
    // four corners
    const double edge = std::log(100.0 * bs[std::min(i + 1, bs.size() - 1)]);
    for (std::size_t j = 0; j < psis.size(); ++j) {
      const double psi = psis[j];
      if (j > 0 && psis[j - 1] >= edge)
        break;
      const pg::Proposal prop(b, psi);
      long closeCalls = 0;

      // the running chain, from an exact draw past a burn-in
      pg::TargetCache cache;
      double x = sumDraw(b, psi, rng);
      for (int s = 0; s < burnIn; ++s)
        x = pg::stepRow(prop, x, rng, words, ws, cache).omega;
      long steps = 0, accepted = 0;
      const double cR = timeIt(
        [&] {
          const pg::StepResult r = pg::stepRow(prop, x, rng, words, ws, cache);
          x = r.omega;
          ++steps;
          accepted += r.accepted;
          closeCalls += r.closeCall;
        },
        budget
      );

      double cz[3];
      for (int k = 0; k < 3; ++k) {
        double x0 = pgMean(b, psi) + zs[k] * pgSd(b, psi);
        if (!(x0 > 0.0))
          x0 = pgMean(b, psi) / 20.0;
        cz[k] = timeIt(
          [&] {
            pg::TargetCache none;
            const pg::StepResult r =
              pg::stepRow(prop, x0, rng, words, ws, none);
            closeCalls += r.closeCall;
            sink = sink + r.omega;
          },
          budget
        );
      }

      // a row's first step after a sum draw: the draw untimed, the step
      // with an empty cache
      double firstTotal = 0.0;
      long firstSteps = 0;
      const double t0 = now();
      while (firstSteps < 3 || now() - t0 < budget) {
        const double x0 = sumDraw(b, psi, rng);
        pg::TargetCache none;
        const double t = now();
        const pg::StepResult r = pg::stepRow(prop, x0, rng, words, ws, none);
        firstTotal += now() - t;
        closeCalls += r.closeCall;
        ++firstSteps;
      }
      const double first = firstTotal / firstSteps;

      const double cS = timeIt([&] { sink = sink + sumDraw(b, psi, rng); }, budget);
      const double logRatio = std::log(cR / cS);
      table[i * psis.size() + j] = logRatio;
      std::printf(
        "%g %g %d | %.2f | %.3f | %.2f %.2f %.2f | %.2f | %.2f | %.3f | %ld\n",
        psi,
        b,
        prop.numTerms(),
        1e6 * cR,
        static_cast<double>(accepted) / steps,
        1e6 * cz[0],
        1e6 * cz[1],
        1e6 * cz[2],
        1e6 * first,
        1e6 * cS,
        logRatio,
        closeCalls
      );
      std::fflush(stdout);
    }
  }

  if (!levelsOnly)
    std::printf("# log(c_R / c_S) by b (rows) and |psi| in {0, 2, 4, 8, 12, 16, "
              "18, 20} (columns); NAN where not timed\n");
  for (std::size_t i = 0; i < bs.size() && !levelsOnly; ++i) {
    std::printf("  {");
    for (std::size_t j = 0; j < psis.size(); ++j)
      std::printf(
        "%s%.3f",
        j ? ", " : "",
        table[i * psis.size() + j]
      );
    std::printf("}, // b %g\n", bs[i]);
  }

  // the level order's threshold: at the mean, levels 0, 1, 2 against 2, 0, 1
  std::printf("# level order at the mean: psi b K | 0, 1, 2 | 2, 0, 1 (us)\n");
  const int lowFirst[pg::kNumLevels] = {0, 1, 2};
  const int twoFirst[pg::kNumLevels] = {2, 0, 1};
  const std::vector<double> orderShapes =
    levelsOnly ? std::vector<double>{1e5, 2e5, 5e5, 1e6, 2e6, 5e6, 1e7}
               : std::vector<double>{1e5, 1e6, 1e7, 1e8};
  const std::vector<double> orderPsis =
    levelsOnly ? std::vector<double>{0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20}
               : std::vector<double>{0, 4, 8, 12, 15};
  for (double b : orderShapes) {
    for (double psi : orderPsis) {
      const pg::Proposal prop(b, psi);
      const double x = pgMean(b, psi);
      std::printf(
        "%g %g %d | %.2f | %.2f\n",
        psi,
        b,
        prop.numTerms(),
        1e6 * levelsUntilDecided(prop, x, lowFirst, budget),
        1e6 * levelsUntilDecided(prop, x, twoFirst, budget)
      );
      std::fflush(stdout);
    }
  }
  ext_rng_destroy(rng);
  return 0;
}
