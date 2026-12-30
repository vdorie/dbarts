// The latents of a row of a large total (bartcore/gammarows.hpp), and the
// Poisson draw they take, each against what it is meant to be:
//
// - the Poisson draw: the bounds its shortcuts stand on, its probabilities, and
//   its draws' distribution;
// - the choice of a row's latents from the data;
// - f and g against values at 200 digits, and how far apart they are;
// - the latents taken together: the kernels they make, averaged over the
//   latents, are the row's likelihood;
// - one row under a normal prior, whose chain settles at the posterior, with
//   the package's mixtures and with worse ones; and that such a chain shows it
//   when the choice of a latent follows the fit, or a block is kept whatever
//   its ratio;
// - rows of the largest and smallest numbers a fit may hold.
//
// Draws come from the suite's own generators, so it neither shifts nor is
// shifted by any other suite's.

#include "assert.hpp"
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <vector>

#include <Rmath.h>

#include <external/poissonHat.h>
#include <external/random.h>

#include <bartcore/gammarows.hpp>

namespace {

using bartcore::GammaLatent;
using bartcore::GammaRowDraw;
using bartcore::GammaRows;
using bartcore::GammaRowTestSettings;
using bartcore::RowTotals;

/// log f and log g at theta and x, each with its condition.
struct MixtureRef {
  double theta;
  double x;
  double logF;
  double conditionF;
  double logG;
  double conditionG;
};

/// The log of the chance of k at a mean, with its condition.
struct PoissonRef {
  double k;
  double mean;
  double logProbability;
  double condition;
};

#include "gammarows_refs.inc"

constexpr double kEps = std::numeric_limits<double>::epsilon();
/// More than the roundings any one term of a reference's condition goes
/// through, so a value further off than this many eps times its condition is no
/// rounding.
constexpr double kRoundings = 16.0;

ext_rng* createRng(std::uint_least32_t seed) {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, seed);
  return rng;
}

/// The three bounds of poissonHat.h, over a grid of points close enough for
/// each count of a small mean to be met many times, and close to the ends,
/// where the hat goes to infinity.
void testPoissonHat() {
  std::vector<double> points;
  for (int i = 1; i < 20000; ++i) points.push_back(i / 40000.0);
  for (double e = -12.0; e < -4.0; e += 0.01)
    points.push_back(std::pow(10.0, e));

  double most = 0.0;
  bool sure = true, refuses = true;
  for (double e = 1.0; e < 15.0; e += e < 3.0 ? 0.01 : 0.5) {
    const double mean = std::pow(10.0, e);
    const PoissonHat hat = poissonHatAt(mean);
    for (double us : points) {
      for (double u : {us - 0.5, 0.5 - us}) {
        const double k = poissonHatCount(&hat, mean, u, us);
        const double kept =
          k < 0.0 ? 0.0
                  : std::exp(poissonLogProbability(k, mean)) *
                      (hat.a / (us * us) + hat.b) / hat.height;
        most = std::max(most, kept);
        sure = sure && (us < poissonSureFrom || kept >= hat.sureHeight);
        refuses = refuses && (us >= poissonRefusedBelow || kept <= us);
      }
    }
  }
  printf("gammarows: the Poisson hat keeps a count at most %.4f\n", most);
  check(most <= 1.0, "gammarows: the Poisson hat is above every count");
  check(sure, "gammarows: the Poisson hat's sure counts are kept anyway");
  check(refuses, "gammarows: the counts refused unseen are refused anyway");
}

void testPoisson() {
  bool agrees = true;
  for (const PoissonRef& ref : kPoissonRefs) {
    // the first term that Stirling's series leaves out, from 10 up
    const double left = 1e-12;
    agrees =
      agrees &&
      std::fabs(poissonLogProbability(ref.k, ref.mean) - ref.logProbability) <=
        left + kRoundings * kEps * ref.condition;
  }
  check(agrees, "gammarows: a Poisson count's probability");

  ext_rng* rng = createRng(61);
  char what[64];
  for (double mean : {0.05, 0.7, 9.9, 10.0, 12.4, 26.0, 1e3, 1e8, 1e15}) {
    std::snprintf(what, sizeof what, "Poisson, mean %g", mean);
    checkUniform("gammarows", what, [&] {
      const double k = ext_rng_simulatePoisson(rng, mean);
      const double below = k > 0.0 ? Rf_ppois(k - 1.0, mean, 1, 0) : 0.0;
      const double at =
        ext_rng_simulateContinuousUniform(rng) * Rf_dpois(k, mean, 0);
      return std::min(below + at, 1.0);
    });
  }
  check(
    ext_rng_simulatePoisson(rng, 0.0) == 0.0,
    "gammarows: a Poisson count of mean 0"
  );
  ext_rng_destroy(rng);
  printf("ok: the Poisson draw\n");
}

void testChoice() {
  const RowTotals trials = RowTotals::ofTrials(3.0, 997.0);
  const RowTotals none = RowTotals::ofTrials(0.0, 400.0);
  const RowTotals all = RowTotals::ofTrials(400.0, 0.0);
  const RowTotals count = RowTotals::ofCount(0.0, 1e300);
  check(
    trials.total() == 1000.0 && trials.ownOdds == 3.0 / 997.0 &&
      none.ownOdds == 0.5 / 400.0 && all.ownOdds == 400.0 / 0.5 &&
      count.ownOdds == 0.5 / 1e300 && count.failures == 1e300,
    "gammarows: a row's own odds"
  );

  // the rule as it is meant: the larger of the shares of successes against the
  // larger of the shares of failures
  bool rarer = true;
  for (double own : {1e-9, 0.01, 0.5, 1.1, 3.0, 1e9}) {
    for (double overall : {1e-7, 0.02, 0.8, 1.3, 40.0, 1e8}) {
      const double p = own / (1.0 + own), q = overall / (1.0 + overall);
      rarer = rarer && RowTotals{1.0, 1.0, own}.goesUp(overall) ==
                         (std::max(p, q) <= std::max(1.0 - p, 1.0 - q));
    }
  }
  check(rarer, "gammarows: a row goes by the rarer of its two");

  check(
    bartcore::centralShape(4.0) == 12.0 && bartcore::centralShape(1.0) == 3.0 &&
      bartcore::centralShape(0.0) == 1.5,
    "gammarows: a center from the Poisson count"
  );

  // near its center the kernel bends by a, so a row held steps by
  // tilt / (a + held) in psi, which is to be the longest move; one whose own
  // step, tilt / a, is shorter is not held
  const double a = 4.0;
  bool holds = true;
  for (double longest : {1.0, 3.0}) {
    const double h = longest / std::sqrt(a);
    const double step = std::log(1.0 + h + h * h / 3.0);
    const double free = a * step;
    holds = holds && bartcore::heldPrecision(-1.0, a, longest) == 0.0 &&
            bartcore::heldPrecision(0.99 * free, a, longest) == 0.0;
    for (double tilt : {1.01 * free, 1e3 * free, 1e12 * free}) {
      const double held = bartcore::heldPrecision(tilt, a, longest);
      holds = holds && held > 0.0 &&
              std::fabs(tilt / (a + held) - step) <= 1e-14 * step;
    }
  }
  check(holds, "gammarows: a row far from home is held to its longest move");

  // each comes up, but for one time in 2^63
  ext_rng* rng = createRng(65);
  int numLongest[2] = {0, 0};
  for (int i = 0; i < 64; ++i)
    ++numLongest[GammaRows::drawLongestMove(rng) == bartcore::kLongestMoves[1]];
  check(
    numLongest[0] > 0 && numLongest[1] > 0,
    "gammarows: both of the longest moves come up"
  );
  ext_rng_destroy(rng);

  const GammaRows rows;
  check(
    rows.takes(bartcore::kLeastLargeTotal) &&
      !rows.takes(std::nextafter(bartcore::kLeastLargeTotal, 0.0)),
    "gammarows: the least total by default"
  );
  printf("ok: the choice of a row's latents\n");
}

double logMixture(double theta, double x) {
  return bartcore::withLogGammaMixture(
    theta, x, 0.0, [](const auto& mixture) { return mixture.log(); }
  );
}

void testMixtures() {
  bool f = true, g = true;
  for (const MixtureRef& ref : kMixtureRefs) {
    f = f && std::fabs(
               bartcore::logGammaLogDensity(ref.theta, ref.x) - ref.logF
             ) <= kRoundings * kEps * ref.conditionF;
    g = g && std::fabs(logMixture(ref.theta, ref.x) - ref.logG) <=
               kRoundings * kEps * ref.conditionG;
  }
  check(f, "gammarows: the log density of a log gamma variable");
  check(g, "gammarows: the log density of its mixture");

  // the sd of log(f / g) under f, by the trapezoid rule in x, on which the sums
  // of so smooth a function are exact but for its tails. Each bound is about
  // twice what the generator reports at the end of the piece that is worst.
  const struct {
    double least, greatest, bound;
  } pieces[] = {{12.0, 1e15, 5e-4}, {1.5, 11.999, 6e-4}};
  for (const auto& piece : pieces) {
    double worst = 0.0;
    const int numShapes = 40;
    for (int i = 0; i <= numShapes; ++i) {
      const double a = std::exp(
        std::log(piece.least) +
        i * std::log(piece.greatest / piece.least) / numShapes
      );
      const double theta = 1.0 / std::sqrt(a);
      double sums[3] = {0.0, 0.0, 0.0};
      for (double x = -12.0 - 6.0 * theta; x < 8.0; x += 0.01) {
        const double logF = bartcore::logGammaLogDensity(theta, x);
        const double density = std::exp(logF);
        if (density < 1e-16) continue;
        const double d = logF - logMixture(theta, x);
        sums[0] += density;
        sums[1] += density * d;
        sums[2] += density * d * d;
      }
      const double mean = sums[1] / sums[0];
      worst = std::max(worst, std::sqrt(sums[2] / sums[0] - mean * mean));
    }
    printf("gammarows: shapes %g to %g, sd of log(f / g) at most %.2g\n",
           piece.least, piece.greatest, worst);
    check(worst <= piece.bound, "gammarows: the mixtures are close");
  }

  // the least center's, from the middle of its table's reach to where a double
  // is all but out: past the table it is LeftTail's, then that alone
  const GammaRows rows;
  const GammaLatent least = {0.0, std::sqrt(bartcore::centralShape(0.0))};
  double worstLeft = 0.0, worstFar = 0.0;
  for (double x = -8.0; x > -1e4; x -= std::max(0.05, -0.01 * x)) {
    const double off = std::fabs(rows.logRatio(least, x / least.slope));
    worstLeft = std::max(worstLeft, off);
    if (x < -50.0) worstFar = std::max(worstFar, off);
  }
  printf("gammarows: to the left, |log(f / g)| at most %.2g, and %.2g far out\n",
         worstLeft, worstFar);
  check(worstLeft < 0.05 && worstFar < 1e-9,
        "gammarows: g keeps by f to the left of every table");
  printf("ok: the mixtures\n");
}

/// A row's log likelihood at log-odds \p psi.
double logLikelihood(const RowTotals& totals, double psi) {
  return psi <= 0.0 ? totals.successes * psi -
                        totals.total() * std::log1p(std::exp(psi))
                    : -totals.failures * psi -
                        totals.total() * std::log1p(std::exp(-psi));
}

/// A row's own numbers and the odds of the data it stands in.
struct Row {
  RowTotals totals;
  double overallOdds;
};

/// \brief The kernels of \p row, averaged over the latents.
///
/// With J(psi; A) the row's normal kernel times f / g for latents A drawn at
/// \p psi, the mean of J(psi'; A) / J(psi; A) is L(psi') / L(psi) for every psi'
/// near enough for it to have a variance. A wrong gamma rate, Poisson mean,
/// label, center, hold or ratio breaks it. Returns how far the mean of 400,000
/// draws is off, in standard errors, the worse of the two at 0.4 \p sd to either
/// side.
double kernelsAreOff(
  const Row& row, double psi, double sd, double excess, ext_rng* rng
) {
  const int numDraws = 400000;
  const RowTotals& totals = row.totals;
  GammaRows rows;
  GammaRowTestSettings settings;
  settings.excess = excess;
  rows.setTestSettings(settings);
  const double to[2] = {psi - 0.4 * sd, psi + 0.4 * sd};
  double sums[2] = {0.0, 0.0}, squares[2] = {0.0, 0.0};
  bool same = true;
  for (int i = 0; i < numDraws; ++i) {
    GammaLatent latent;
    const GammaRowDraw drawn =
      rows.draw(totals, row.overallOdds, GammaRows::drawLongestMove(rng), psi,
                rng, latent);
    // x comes back from its origin with two roundings of sqrt(a) psi, which
    // move the logs by under 1,000 times as much where that is under 1,500, and
    // by some 10 times where a row far to the right has it under 50,000
    const double again = rows.logRatio(latent, psi);
    same = same && std::fabs(again - drawn.logRatio) <= 1e-9;
    const double from = psi - drawn.response;
    for (int j = 0; j < 2; ++j) {
      const double at = to[j] - drawn.response;
      const double ratio =
        std::exp(0.5 * drawn.weight * (from - at) * (from + at) +
                 rows.logRatio(latent, to[j]) - drawn.logRatio);
      sums[j] += ratio;
      squares[j] += ratio * ratio;
    }
  }
  check(same, "gammarows: a row's ratio from what it keeps");
  double worst = 0.0;
  for (int j = 0; j < 2; ++j) {
    const double mean = sums[j] / numDraws;
    const double se =
      std::sqrt((squares[j] / numDraws - mean * mean) / numDraws);
    const double wanted =
      std::exp(logLikelihood(totals, to[j]) - logLikelihood(totals, psi));
    const double z = (mean - wanted) / se;
    worst = std::max(worst, std::fabs(z));
    if (std::fabs(z) > 3.5)
      printf("gammarows: %g of %g from %g, excess %g: mean %.6f, wanted %.6f, "
             "z %.1f\n",
             totals.successes, totals.total(), psi, excess, mean, wanted, z);
  }
  return worst;
}

/// Rows of every kind, at 4.5 of the standard errors in 62 places: one in 2,400
/// for all by chance.
void testKernels() {
  ext_rng* rng = createRng(62);
  const Row cases[] = {
    {RowTotals::ofTrials(2.0, 998.0), 0.002},  // up, few
    {RowTotals::ofTrials(0.0, 500.0), 0.01},   // up, none
    {RowTotals::ofTrials(640.0, 360.0), 1.5},  // down, many
    {RowTotals::ofCount(3.0, 0.4), 10.0},      // down, a small shape
    {RowTotals::ofCount(40.0, 1e8), 1e-7},     // up, near Poisson
    {RowTotals::ofTrials(2.6, 4.9), 0.3},      // not whole
  };
  double worst = 0.0;
  for (const Row& row : cases) {
    const RowTotals& totals = row.totals;
    // near the row's own odds, and so far on either side that one of the two is
    // held; the information there gives the steps
    for (double away : {0.0, 1.5}) {
      const bool up = totals.goesUp(row.overallOdds);
      const double psi = std::log(totals.ownOdds) + (up ? -away : away);
      const double share = 1.0 / (1.0 + std::exp(-psi));
      const double sd =
        1.0 / std::sqrt(totals.total() * share * (1.0 - share) + 1.0);
      for (double excess : {0.0, 0.7})
        worst = std::max(worst, kernelsAreOff(row, psi, sd, excess, rng));
    }
  }
  // no successes, where so few are expected that the table gives way to
  // LeftTail, past it, and where the expected number is under every double
  for (double psi : {-26.0, -29.0, -31.0, -80.0, -1100.0})
    worst = std::max(
      worst, kernelsAreOff({RowTotals::ofTrials(0.0, 500.0), 0.01}, psi, 1.0,
                           0.0, rng));
  // all successes, going up from where exp(psi) is past every double; an
  // ordinary fit takes a lone such row there
  for (double psi : {1415.0, 3000.0})
    worst = std::max(
      worst, kernelsAreOff({RowTotals::ofTrials(100.0, 0.0), 0.001}, psi, 0.1,
                           0.0, rng));
  printf("gammarows: the kernels over the latents, greatest |z| %.2f\n", worst);
  check(worst <= 4.5, "gammarows: the kernels average to the likelihood");
  ext_rng_destroy(rng);
}

/// What a chain does with a row, right or wrong in one way.
enum class Fault { none, directionFollowsFit, keepsAll };

/// How far a chain of one row under a normal prior is from the posterior.
struct ChainResult {
  double z;    ///< the greatest, over five numbers, in standard errors
  double kept; ///< the share of moves kept
};

/// \brief A chain of a row whose log-odds have a normal prior.
///
/// Each sweep draws the latents, moves psi by its normal conditional given them
/// and keeps the move by the ratio. The five numbers are psi's mean and the
/// shares below the posterior's 10, 30, 70 and 90 percent points, each with the
/// standard error of 200 batch means.
ChainResult runChain(
  const Row& row, double priorMean, double priorSd, double excess, Fault fault,
  ext_rng* rng
) {
  // the posterior on a grid past both the prior's mean and the row's own odds;
  // the trapezoid rule is exact here but for rounding
  const int numPoints = 40000;
  const double own = std::log(row.totals.ownOdds);
  const double low = std::min(priorMean, own) - 9.0 * priorSd;
  const double by =
    (std::max(priorMean, own) + 9.0 * priorSd - low) / numPoints;
  std::vector<double> logDensity(numPoints + 1);
  for (int i = 0; i <= numPoints; ++i) {
    const double score = (low + by * i - priorMean) / priorSd;
    logDensity[i] =
      logLikelihood(row.totals, low + by * i) - 0.5 * score * score;
  }
  const std::vector<double> density = normalizedFromLogWeights(logDensity);
  double wanted[5] = {0.0, 0.1, 0.3, 0.7, 0.9};
  double points[4];
  double below = 0.0;
  int next = 0;
  for (int i = 0; i <= numPoints; ++i) {
    wanted[0] += density[i] * (low + by * i);
    below += density[i];
    while (next < 4 && below >= wanted[next + 1]) {
      // the point lies midway to the next of the grid, below which this sum is
      points[next] = low + by * (i + 0.5);
      wanted[++next] = below;
    }
  }

  GammaRows rows;
  GammaRowTestSettings settings;
  settings.excess = excess;
  rows.setTestSettings(settings);

  const int numBatches = 200, batchLength = 5000, numBurnIn = 1000;
  double sums[5] = {}, squares[5] = {};
  double psi = wanted[0];
  int numKept = 0;
  for (int batch = -1; batch < numBatches; ++batch) {
    double means[5] = {};
    const int length = batch < 0 ? numBurnIn : batchLength;
    for (int i = 0; i < length; ++i) {
      double overallOdds = row.overallOdds;
      if (fault == Fault::directionFollowsFit)
        // up under the posterior's mean, down over it
        overallOdds = std::exp(psi - wanted[0]) / row.totals.ownOdds;
      GammaLatent latent;
      const GammaRowDraw drawn =
        rows.draw(row.totals, overallOdds, GammaRows::drawLongestMove(rng),
                  psi, rng, latent);
      const double priorWeight = 1.0 / (priorSd * priorSd);
      const double weight = drawn.weight + priorWeight;
      const double mean =
        (drawn.weight * drawn.response + priorWeight * priorMean) / weight;
      const double proposed =
        mean + ext_rng_simulateStandardNormal(rng) / std::sqrt(weight);
      const double logRatio = rows.logRatio(latent, proposed) - drawn.logRatio;
      if (fault == Fault::keepsAll ||
          std::log(ext_rng_simulateContinuousUniform(rng)) <= logRatio) {
        psi = proposed;
        numKept += batch >= 0;
      }
      means[0] += psi;
      for (int j = 0; j < 4; ++j) means[j + 1] += psi < points[j];
    }
    if (batch < 0) continue;
    for (int j = 0; j < 5; ++j) {
      const double mean = means[j] / batchLength;
      sums[j] += mean;
      squares[j] += mean * mean;
    }
  }
  ChainResult result = {
    0.0, static_cast<double>(numKept) / (numBatches * batchLength)
  };
  for (int j = 0; j < 5; ++j) {
    const double mean = sums[j] / numBatches;
    const double se =
      std::sqrt((squares[j] / numBatches - mean * mean) / (numBatches - 1));
    result.z = std::max(result.z, std::fabs((mean - wanted[j]) / se));
  }
  return result;
}

void testChains() {
  ext_rng* rng = createRng(63);
  const struct {
    const char* what;
    Row row;
    double priorMean, priorSd;
  } cases[] = {
    {"1 of 4", {RowTotals::ofTrials(1.0, 3.0), 1.0}, 0.0, 1.5},
    {"3 of 6", {RowTotals::ofTrials(3.0, 3.0), 1.0}, 0.0, 1.5},
    {"0 of 6", {RowTotals::ofTrials(0.0, 6.0), 1.0}, 0.0, 1.5},
    {"2 of 1000", {RowTotals::ofTrials(2.0, 998.0), 0.01}, -5.0, 1.5},
    {"600 of 1000", {RowTotals::ofTrials(600.0, 400.0), 2.0}, 0.0, 1.5},
    {"a count of 30, shape 0.5", {RowTotals::ofCount(30.0, 0.5), 9.0}, 2.0,
     1.5},
    // its prior is far above its count, or its count far above its prior
    {"0 of 1000 at even odds", {RowTotals::ofTrials(0.0, 1000.0), 1.0}, 0.0,
     0.7},
    {"900 of 1e6 at 1e-5", {RowTotals::ofTrials(900.0, 999100.0), 1e-5}, -11.5,
     0.1},
    // its fit goes where none is expected, to either side of the table's end
    {"0 of 500 far down", {RowTotals::ofTrials(0.0, 500.0), 0.01}, -29.0, 4.0},
  };
  // 18 chains of 5 numbers: one is further off than this once in 3,500 runs, by
  // t on 199 degrees of freedom
  const double bound = 4.8;
  for (const auto& c : cases) {
    for (double excess : {0.0, 0.7}) {
      const ChainResult result =
        runChain(c.row, c.priorMean, c.priorSd, excess, Fault::none, rng);
      printf("gammarows: %s, excess %g: greatest |z| %.2f, kept %.4f\n", c.what,
             excess, result.z, result.kept);
      check(result.z <= bound, "gammarows: a row's chain has its posterior");
      check(excess > 0.0 || result.kept > 0.98,
            "gammarows: the normals of every fit keep nearly every move");
    }
  }

  // the first of them sees each way to be wrong
  const struct {
    const char* what;
    double excess;
    Fault fault;
  } faults[] = {
    {"a direction by the fit", 0.0, Fault::directionFollowsFit},
    {"every move kept", 0.7, Fault::keepsAll},
  };
  for (const auto& f : faults) {
    const ChainResult result = runChain(
      cases[0].row, cases[0].priorMean, cases[0].priorSd, f.excess, f.fault, rng
    );
    printf("gammarows: %s: greatest |z| %.1f\n", f.what, result.z);
    check(result.z > 2.0 * bound, "gammarows: a row's chain sees a fault");
  }
  ext_rng_destroy(rng);
  printf("ok: a row's chain\n");
}

/// Whether 200 draws of \p totals at \p psi, and their ratios there and at the
/// response, are the numbers they must be.
bool drawsAreFinite(
  const GammaRows& rows, const RowTotals& totals, double overallOdds,
  double psi, ext_rng* rng
) {
  bool finite = true;
  for (int i = 0; i < 200; ++i) {
    GammaLatent latent;
    const GammaRowDraw drawn =
      rows.draw(totals, overallOdds, GammaRows::drawLongestMove(rng), psi, rng,
                latent);
    const double again = rows.logRatio(latent, psi);
    const double next = rows.logRatio(latent, drawn.response);
    finite = finite && std::isfinite(drawn.response) &&
             std::isfinite(drawn.weight) && drawn.weight > 0.0 &&
             std::isfinite(drawn.logRatio) && std::isfinite(again) &&
             !std::isnan(next);
  }
  return finite;
}

/// Counts and shapes at the ends of what a fit may hold stay finite, at fits
/// from where the mean is the count to so far off that the expected number is
/// near the ends that GammaRows::draw() names; and so do trials, all of one
/// kind, whose fit runs off with them.
void testRange() {
  ext_rng* rng = createRng(64);
  const GammaRows rows;
  bool finite = true;
  std::size_t numRows = 0;
  for (double y : {0.0, 1.0, 7.0, 1e3, 1e6, 1e15}) {
    for (double r : {1e-6, 0.3, 40.0, 1e6, 1e15, 1e100, 1e300}) {
      const RowTotals totals = RowTotals::ofCount(y, r);
      if (!rows.takes(totals.total())) continue;
      for (double overallMean : {1e-3, 1.0, 1e6}) {
        for (double away : {-300.0, -30.0, -3.0, 0.0, 3.0, 30.0, 300.0}) {
          const double psi = std::log(std::max(y, 0.5)) - std::log(r) + away;
          finite =
            drawsAreFinite(rows, totals, overallMean / r, psi, rng) && finite;
          ++numRows;
        }
      }
    }
  }
  for (double trials : {100.0, 1e6, 1e150}) {
    for (double overallOdds : {1e-160, 1.0, 1e160}) {
      for (double away : {700.0, 1400.0, 1415.0, 2000.0, 1e5}) {
        finite = drawsAreFinite(rows, RowTotals::ofTrials(trials, 0.0),
                                overallOdds, away, rng) &&
                 finite;
        finite = drawsAreFinite(rows, RowTotals::ofTrials(0.0, trials),
                                overallOdds, -away, rng) &&
                 finite;
        numRows += 2;
      }
    }
  }
  printf("gammarows: %zu rows at the ends of the range\n", numRows);
  check(finite, "gammarows: rows at the ends of the range are finite");
  ext_rng_destroy(rng);
}

}  // namespace

void runGammarowsTests() {
  testPoissonHat();
  testPoisson();
  testChoice();
  testMixtures();
  testKernels();
  testChains();
  testRange();
}
