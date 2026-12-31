#ifndef BARTCORE_GAMMAROWS_HPP
#define BARTCORE_GAMMAROWS_HPP

/// \file
/// The latents of a row of a large total. Such a row's likelihood in its
/// log-odds psi, for y successes among N, is
///
///   L(psi) = u^y / (1 + u)^N,  u = exp(psi).
///
/// A Polya-Gamma latent makes it normal, but holds the row far tighter than its
/// likelihood does where u is far from 1, and takes a time that grows with N.
/// The latents here do neither. Given psi a row draws, in turn:
///
/// 1. x, a gamma variable of shape N and rate 1 + u where the row goes "up",
///    1 + 1 / u where it goes "down". It leaves the kernel
///    exp(l s psi - x exp(s psi)), with s = 1 and l = y going up, s = -1 and
///    l = N - y going down.
/// 2. m, a Poisson number of mean c x exp(s psi), which tells how large
///    x exp(s psi) is. Given m the kernel is the same, of l + m and (1 + c) x.
/// 3. One of the normals of a mixture g close to f, the density of the log of a
///    Gamma(a, 1) variable (log_gamma_mixture.hpp). With
///    e = log((1 + c) x) + s psi the kernel is exp((l + m - a) s psi) f(e),
///    whatever a is, and the normal stands in for f.
///    Far to the left f falls more slowly than g can, and there g has one part
///    more, no table's (LeftTail).
/// 4. Where l + m is so far above a that this would send the row where g does
///    not reach, a normal of mean psi that holds it back.
///
/// The row is then normal in psi, a response and a weight, and what that leaves
/// out is f / g. A block of draws made given the responses and weights is exact
/// once it is kept with probability min(1, W' / W), else undone, W being the
/// product over the rows of f / g at the fit it began at and W' at the one it
/// proposes, if the block is reversible for the normal model that the responses
/// and weights make. A sweep over the trees in one fixed order is not, even
/// where the draw of each tree is. It is exact if it keeps its direction, first
/// tree to last or last to first, until it is refused, and then turns round.
///
/// A block of trees that begins with every leaf value of its forest at 0 is kept
/// whatever W' / W. No draw lands there, so the posterior stands; a fit starts
/// there, where a refusal would leave k's draw nothing to go by.
///
/// The sum of the rows' log(f / g) may come out as no number at a fit far off,
/// which must refuse, from a start at 0 too.
///
/// All of it rests on the latents telling no more of the fit than their
/// distributions do. Which way a row goes, a, and the length of the hold in 4
/// may be functions of the data, of m and of coins thrown apart from the state,
/// never of the fit, nor of whether a block was refused or which way the next
/// will go. The functions that choose them are not handed psi; what a caller
/// passes them may not follow the fit either.
///
/// Where the log-odds are of several parts, forests or the numbers that
/// multiply them, each part's draws are a block of their own, decided before
/// the next begins and with a direction of its own if it is a sweep.
///
/// Where a forest gives some row a weight of its own other than 1, the parts'
/// draws are conditionals of different joint distributions, and a block has no
/// one likelihood to be held to. No row then takes these latents.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include <external/nmath.h>
#include <external/random.h>

#include "log_gamma_mixture.hpp"
#include "logsum.hpp"

namespace bartcore {

/// The least total whose row takes these latents and not a Polya-Gamma one, at
/// least 1. This and the three constants below decide how fast a fit is and how
/// far a sweep moves it, not what it settles at.
inline constexpr double kLeastLargeTotal = 100.0;
/// The share c of x exp(s psi) that is m's mean. A row is held 1 + c times as
/// tightly as without m; a smaller c tells the size of x exp(s psi) less well.
inline constexpr double kPoissonShare = 0.5;
/// The least that m counts as in a: an m of 0 says only that x exp(s psi) is
/// small. A smaller one lets a leaf move further where its rows are counts of
/// small shapes, and has blocks of many rows refused more often.
inline constexpr double kLeastPoissonNumber = 0.5;
/// The most of its own sds that a row is let move in a sweep, one for all rows
/// by a fair coin. The longer brings a row home in few sweeps; the shorter
/// frees a leaf that a row far from home shares with rows that are not.
inline constexpr double kLongestMoves[2] = {1.0, 3.0};

/// What the data say of a row, which is all that the choice of its way up or
/// down reads.
struct RowTotals {
  double successes; ///< y
  double failures;  ///< N - y, held apart: y + r loses a y to rounding
  /// The odds of a success by the row's own data, positive.
  double ownOdds;

  /// Successes and failures among trials; none counts as one half in the odds.
  /// A weight that counts copies of the row multiplies both.
  static RowTotals ofTrials(double successes, double failures) {
    return {
      successes, failures, std::max(successes, 0.5) / std::max(failures, 0.5)
    };
  }
  /// A negative binomial count \p y of shape \p r, whose odds are its mean over
  /// r. A weight multiplies both.
  static RowTotals ofCount(double y, double r) {
    return {y, r, std::max(y, 0.5) / r};
  }

  double total() const { return successes + failures; }

  /// Whether the row goes up, by the rarer of successes and failures, since its
  /// weight grows with the expected number of what it goes by. That is told by
  /// two guesses, the row's own odds and \p overallOdds, those of the data as a
  /// whole: a count's at its offset, a trials row's whatever the offsets
  /// (oddsOfRows). The product is at most 1 just when the larger of their two
  /// shares of successes is at most the larger share of failures.
  bool goesUp(double overallOdds) const { return ownOdds * overallOdds <= 1.0; }
};

/// The odds of a success over those of \p numRows rows that \p isIn holds for,
/// whatever their offsets. \p totalsOf gives a row's totals, of trials.
template <typename IsIn, typename TotalsOf>
double oddsOfRows(std::size_t numRows, IsIn isIn, TotalsOf totalsOf) {
  double successes = 0.0, failures = 0.0;
  for (std::size_t i = 0; i < numRows; ++i) {
    if (!isIn(i)) continue;
    const RowTotals totals = totalsOf(i);
    successes += totals.successes;
    failures += totals.failures;
  }
  return RowTotals::ofTrials(successes, failures).ownOdds;
}

/// a: (1 + c) times x exp(s psi) as \p m tells it.
inline double centralShape(double m) {
  return (1.0 + kPoissonShare) / kPoissonShare *
         std::max(m, kLeastPoissonNumber);
}
static_assert(
  (1.0 + kPoissonShare) / kPoissonShare * kLeastPoissonNumber >=
    kLeastGammaShape,
  "every center has a mixture"
);

/// The precision of the normal that holds back a row whose kernel is
/// exp(\p tilt s psi) f(e), f of shape \p a: with it a row far below its count
/// goes up by about \p longestMove of the sds of f and no further. A row that
/// LeftTail holds, its normals the wider, goes up by as many as 13 of them, but
/// from too far left to overshoot. 0 where the kernel asks for no longer move
/// by itself.
inline double heldPrecision(double tilt, double a, double longestMove) {
  if (tilt <= 0.0) return 0.0;
  const double h = longestMove / std::sqrt(a);
  return std::max(tilt / std::log1p(h + h * h / 3.0) - a, 0.0);
}

/// The mixture g of log_gamma_mixture.hpp at one theta and x.
template <std::size_t numParts>
class LogGammaMixture {
public:
  /// \p excess, 0 in every fit, moves the whole mixture up by that much of x,
  /// whose sd under f is about 1, which makes the table worse and the draws no
  /// less exact.
  LogGammaMixture(
    const LogGammaPiece<numParts>& piece,
    double theta,
    double x,
    double excess
  ) {
    const auto& c = piece.coefficients;
    const double s = piece.scale * theta + piece.shift;
    double parameters[3 * numParts]; // each part's nu, then tau, then w
    for (std::size_t j = 0; j < 3 * numParts; ++j)
      parameters[j] = ((c[3][j] * s + c[2][j]) * s + c[1][j]) * s + c[0][j];
    x -= excess;

    double exponents[numParts];
    for (std::size_t k = 0; k < numParts; ++k) {
      tau_[k] = parameters[numParts + k];
      deviates_[k] = tau_[k] * x - parameters[k];
      exponents[k] =
        parameters[2 * numParts + k] - 0.5 * deviates_[k] * deviates_[k];
    }
    double largest = exponents[0];
    for (double exponent : exponents)
      largest = exponent > largest ? exponent : largest;
    double sum = 0.0;
    for (std::size_t k = 0; k < numParts; ++k) {
      shares_[k] = std::exp(exponents[k] - largest);
      sum += shares_[k];
    }
    sum_ = sum;
    log_ = largest + std::log(sum);
  }

  /// log g.
  double log() const { return log_; }

  /// The part \p u, a uniform, falls to, each having its share of g.
  std::size_t partAt(double u) const {
    double left = u * sum_;
    std::size_t k = 0;
    while (k + 1 < numParts && (left -= shares_[k]) > 0.0) ++k;
    return k;
  }

  /// 1 over a part's sd in x.
  double tau(std::size_t part) const { return tau_[part]; }
  /// How many of a part's sds x is above its mean.
  double deviate(std::size_t part) const { return deviates_[part]; }

private:
  double tau_[numParts];
  double deviates_[numParts];
  double shares_[numParts]; // over the largest part's
  double sum_;
  double log_;
};

/// What \p body gives for the mixture at \p theta, above 0 and at most
/// kLeastGammaShape^(-1/2), and \p x.
template <class Body>
auto withLogGammaMixture(double theta, double x, double excess, Body body) {
  if (theta <= kSmallGammaTheta)
    return body(LogGammaMixture(kLargeGammaShapes, theta, x, excess));
  return body(LogGammaMixture(kSmallGammaShapes, theta, x, excess));
}

/// What g holds at the least center, that of an m of 0, beside its table. To
/// the left f falls as exp(a + sqrt(a) x), which every normal is under in the
/// end, so that without this f / g would grow without bound there. That is
/// where a row goes that is all successes or all failures and whose fit has run
/// off with them: the fits of a few would refuse every block to come.
///
/// Normals of one sd, their means spread as exp(sqrt(a) mean), add up to
/// exp(sqrt(a) x) to the letter. Those of means up to kEdge + kSd^2 sqrt(a) add
/// up to it times Phi((kEdge - x) / kSd), and that is this part, which takes
/// over where the table ends: the two together are within 5 percent of f from
/// there on. A row it falls to is held by a normal about its fit, of kSd /
/// sqrt(a) in psi.
class LeftTail {
public:
  /// Whether g has this part at \p theta and \p x. From 8.5 sds past the edge
  /// on it is under the rounding of the table's g, so that to leave it out
  /// there changes nothing. A nearer cut would not be exact: a row that one of
  /// these normals took past it would have to have its block refused.
  static bool reaches(double theta, double x) {
    return x < kEdge + 8.5 * kSd && isLeastCenter(theta);
  }

  explicit LeftTail(double x)
    : room_((kEdge - x) / kSd),
      log_(rootA() * (rootA() + x) + ext_pnorm(room_, 0.0, 1.0, 1, 1)) {}

  /// The log of its density and one of the log \p other together.
  double logWith(double other) const { return logSumExp(log_, other); }
  /// Its share of a density of the log \p both.
  double shareOf(double both) const { return std::exp(log_ - both); }
  /// 1 over a normal's sd in x.
  static constexpr double tau() { return 1.0 / kSd; }
  /// Draws one of its normals given x: how many of its sds x is above its mean.
  double drawDeviate(ext_rng* rng) const {
    return -rootA() * kSd -
           ext_rng_simulateUpperTruncatedNormalScale1(rng, 0.0, room_);
  }

private:
  // the pair that has the two together closest to f
  static constexpr double kEdge = -28.3;
  static constexpr double kSd = 2.0;

  static double rootA() { return std::sqrt(centralShape(0.0)); }
  /// Whether \p theta is that of an m of 0. It is one over the root of the
  /// center wherever it is formed, so equal to the bit.
  static bool isLeastCenter(double theta) { return theta == 1.0 / rootA(); }

  double room_;
  double log_;
};

/// log f of log_gamma_mixture.hpp at \p theta > 0 and \p x; minus infinity
/// where theta x is past what exp takes. Rounding moves it by about
/// 1e-16 x / theta, 1e-8 at an a of 1e15.
inline double logGammaLogDensity(double theta, double x) {
  const double d = theta * x;
  return -(std::expm1(d) - d) / (theta * theta);
}

/// What a row keeps of its latents until the blocks drawn given them are
/// decided: at log-odds psi, x = origin + slope psi, and theta = 1 / |slope|.
struct GammaLatent {
  double origin;
  double slope;
};

/// A row as its trees see it, normal in its log-odds, and its log(f / g) at the
/// log-odds it was drawn at.
struct GammaRowDraw {
  double response;
  double weight;
  double logRatio;
};

/// Settings only tests use; the defaults are every fit's.
struct GammaRowTestSettings {
  /// The least total whose row takes these latents, at least 1.
  double leastTotal = kLeastLargeTotal;
  /// Makes every mixture worse (LogGammaMixture), so that blocks are refused
  /// often enough for a test to see what a refusal does.
  double excess = 0.0;
};

/// The rows of a chain that have large totals: their latents, and the ratio
/// that decides a block drawn given them.
class GammaRows {
public:
  /// Whether a row of \p total takes these latents.
  bool takes(double total) const { return total >= settings_.leastTotal; }

  /// The sweep's longest move, by a coin.
  static double drawLongestMove(ext_rng* rng) {
    return kLongestMoves[ext_rng_simulateBernoulli(rng, 0.5)];
  }

  /// Draws the latents of the row \p totals tells of at \p psi, its log-odds at
  /// the fit, into \p latent. \p overallOdds is RowTotals::goesUp's and
  /// \p longestMove the sweep's; neither may follow the fit.
  ///
  /// Finite wherever the expected number of what the row goes by,
  /// N / (1 + exp(-s psi)), is no more than 1e150.
  GammaRowDraw draw(
    const RowTotals& totals,
    double overallOdds,
    double longestMove,
    double psi,
    ext_rng* rng,
    GammaLatent& latent
  ) const {
    const bool up = totals.goesUp(overallOdds);
    const double sign = up ? 1.0 : -1.0;
    // x exp(s psi), and what it is a share of, a gamma variable of rate 1
    const double unscaled = ext_rng_simulateGamma(rng, totals.total(), 1.0);
    const double rate = unscaled / (1.0 + std::exp(-sign * psi));
    const double m = ext_rng_simulatePoisson(rng, kPoissonShare * rate);

    const double a = centralShape(m);
    const double tilt = (up ? totals.successes : totals.failures) + m - a;
    const double held = heldPrecision(tilt, a, longestMove);

    const double rootA = std::sqrt(a);
    const double theta = 1.0 / rootA;
    // a rate under every double still has a log
    const double x = (rate > kLeastRate
      ? std::log((1.0 + kPoissonShare) * rate / a)
      : std::log((1.0 + kPoissonShare) * unscaled / a) + sign * psi) * rootA;
    latent.slope = sign * rootA;
    latent.origin = x - latent.slope * psi;

    return withLogGammaMixture(
      theta, x, settings_.excess, [&](const auto& mixture) -> GammaRowDraw {
        const std::size_t part =
          mixture.partAt(ext_rng_simulateContinuousUniform(rng));
        double logG = mixture.log();
        double tau = mixture.tau(part), deviate = mixture.deviate(part);
        if (LeftTail::reaches(theta, x)) {
          const LeftTail tail(x);
          logG = tail.logWith(logG);
          if (ext_rng_simulateContinuousUniform(rng) < tail.shareOf(logG)) {
            tau = LeftTail::tau();
            deviate = tail.drawDeviate(rng);
          }
        }
        tau *= rootA; // in psi
        // the weight, and the slope in s psi of the kernel's log at psi
        double weight = tau * tau;
        double slope = tilt - tau * deviate;
        if (held > 0.0) {
          weight += held;
          slope += std::sqrt(held) * ext_rng_simulateStandardNormal(rng);
        }
        return {
          psi + sign * slope / weight,
          weight,
          logGammaLogDensity(theta, x) - logG
        };
      }
    );
  }

  /// log(f / g) of a row at log-odds \p psi, its latents drawn at another.
  /// Minus infinity where f is below every double and g is not; not a number,
  /// which must refuse, where neither can be told.
  double logRatio(const GammaLatent& latent, double psi) const {
    const double theta = 1.0 / std::fabs(latent.slope);
    const double x = latent.origin + latent.slope * psi;
    double logG = withLogGammaMixture(
      theta, x, settings_.excess,
      [](const auto& mixture) { return mixture.log(); }
    );
    if (LeftTail::reaches(theta, x)) logG = LeftTail(x).logWith(logG);
    return logGammaLogDensity(theta, x) - logG;
  }

  /// Replaces the test-only settings.
  void setTestSettings(const GammaRowTestSettings& settings) {
    settings_ = settings;
  }

private:
  /// Above every rate whose log would be wrong for its lack of digits.
  static constexpr double kLeastRate = 0x1p-1000;

  GammaRowTestSettings settings_;
};

/// How many blocks a chain has drawn given GammaRows' latents, whatever part
/// each was of, and how many of them it refused, for tests.
struct GammaBlockCounts {
  std::uint64_t blocks = 0;
  std::uint64_t refused = 0;
};

/// The rows that a chain's last refresh of the latents drew by GammaRows, and
/// the decision on each block drawn given them. A refresh calls clear() and
/// then draw() for each such row, once.
///
/// It knows a row by its fit, which is the row's log-odds less an anchor that
/// no block moves.
class GammaRowSet {
public:
  /// Whether the refreshes to come may draw rows by these latents, as they may
  /// until told otherwise.
  void setIsOn(bool isOn) { isOn_ = isOn; }

  /// Whether a row of \p total takes these latents.
  bool takes(double total) const { return isOn_ && rule_.takes(total); }

  /// Forgets the last refresh's rows.
  void clear() {
    rows_.clear();
    logRatio_ = 0.0;
  }
  bool empty() const { return rows_.empty(); }

  /// Draws row \p row's latents at \p fit and returns it normal in its fit.
  /// \p totals and \p overallOdds are GammaRows::draw's. The first row drawn
  /// throws the coin for the longest move of them all.
  GammaRowDraw draw(
    std::size_t row,
    const RowTotals& totals,
    double overallOdds,
    double anchor,
    double fit,
    ext_rng* rng
  ) {
    if (empty()) longestMove_ = GammaRows::drawLongestMove(rng);
    GammaLatent latent;
    GammaRowDraw drawn =
      rule_.draw(totals, overallOdds, longestMove_, fit + anchor, rng, latent);
    latent.origin += latent.slope * anchor;
    drawn.response -= anchor;
    rows_.push_back({row, latent});
    logRatio_ += drawn.logRatio;
    return drawn;
  }

  /// Whether the next block, which proposes \p fits, one a row of the data, is
  /// kept. It began at the fits that the last one left, the first at those the
  /// rows were drawn at; \p fromZero says that every leaf value it draws was 0
  /// then, which keeps it at any ratio. Takes one uniform whatever the ratio;
  /// one that is no number refuses.
  bool keepsBlock(const double* fits, bool fromZero, ext_rng* rng) {
    double proposed = 0.0;
    for (const Row& row : rows_)
      proposed += rule_.logRatio(row.latent, fits[row.index]);
    const double change = proposed - logRatio_;
    const bool isKept =
      std::log(ext_rng_simulateContinuousUniform(rng)) < change ||
      (fromZero && !std::isnan(change));
    ++counts_.blocks;
    if (isKept)
      logRatio_ = proposed;
    else
      ++counts_.refused;
    return isKept;
  }

  const GammaBlockCounts& counts() const { return counts_; }

  /// GammaRows::setTestSettings, for the refreshes to come.
  void setTestSettings(const GammaRowTestSettings& settings) {
    rule_.setTestSettings(settings);
  }

private:
  struct Row {
    std::size_t index;
    GammaLatent latent; ///< its x a function of the row's fit
  };

  GammaRows rule_;
  bool isOn_ = true;
  std::vector<Row> rows_;
  double longestMove_ = 0.0;
  double logRatio_ = 0.0; ///< the rows' sum at the fits that stand
  GammaBlockCounts counts_;
};

} // namespace bartcore

#endif // BARTCORE_GAMMAROWS_HPP
