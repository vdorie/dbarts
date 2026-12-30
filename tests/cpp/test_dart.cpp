// Component tests for the draw of DART's split weights (DartSplits, DartPrior)
// and for the places that read weights too small for a double: what a forest's
// trees are tallied as, the draw's distribution on held trees against closed
// forms and quadrature, and the arithmetic of its log gammas.
#include "common.hpp"

#include <array>
#include <functional>
#include <numeric>

namespace {

struct OwnedRng {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  explicit OwnedRng(std::uint32_t seed) { ext_rng_setSeed(rng, seed); }
  ~OwnedRng() { ext_rng_destroy(rng); }
};

/// A sum by Kahan's rule.
class CarriedSum {
public:
  void add(double x) {
    const double corrected = x - lost_, next = sum_ + corrected;
    lost_ = (next - sum_) - corrected;
    sum_ = next;
  }
  double value() const { return sum_; }

private:
  double sum_ = 0.0, lost_ = 0.0;
};

/// The larger of \p worst and \p value, NaN where either is: std::max would drop
/// the NaN a failed computation leaves.
double worseOf(double worst, double value) {
  return value > worst || std::isnan(value) ? value : worst;
}

/// The largest |z| of the means of \p numDraws calls of \p next, which writes
/// one value a mean, against \p truth, with standard errors from 200 batches.
/// Draws that follow one another may depend on each other well within a batch.
double largestZ(std::size_t numDraws, const std::vector<double>& truth,
                const std::function<void(double*)>& next) {
  const std::size_t numBatches = 200, size = numDraws / numBatches;
  std::vector<double> drawn(truth.size()), sum(truth.size(), 0.0),
    sumOfSquares(truth.size(), 0.0);
  for (std::size_t b = 0; b < numBatches; ++b) {
    std::vector<double> batch(truth.size(), 0.0);
    for (std::size_t i = 0; i < size; ++i) {
      next(drawn.data());
      for (std::size_t m = 0; m < truth.size(); ++m) batch[m] += drawn[m];
    }
    for (std::size_t m = 0; m < truth.size(); ++m) {
      const double mean = batch[m] / static_cast<double>(size);
      sum[m] += mean;
      sumOfSquares[m] += mean * mean;
    }
  }
  double largest = 0.0;
  const double B = static_cast<double>(numBatches);
  for (std::size_t m = 0; m < truth.size(); ++m) {
    const double mean = sum[m] / B;
    const double se =
      std::sqrt((sumOfSquares[m] / B - mean * mean) / (B - 1.0));
    largest = worseOf(largest, std::fabs(mean - truth[m]) / se);
  }
  return largest;
}

/// log Gamma(x + n) - log Gamma(x), a log at a time.
double sumOfLogs(double x, int n) {
  CarriedSum sum;
  for (int i = 0; i < n; ++i) sum.add(std::log(x + static_cast<double>(i)));
  return sum.value();
}

/// The means of \p values, functions of alpha, where alpha / (alpha + rho) is
/// Beta(a, b) and alpha has the likelihood e^logLikelihood besides, by the
/// trapezoid rule in log alpha.
std::vector<double> meansOverAlpha(
    double a, double b, double rho,
    const std::function<double(double)>& logLikelihood,
    const std::vector<std::function<double(double)>>& values) {
  const double low = -std::log(1e14) / a, high = std::log(1e14) / b;
  const std::size_t numPoints = 20001;
  std::vector<double> logDensity(numPoints), alphas(numPoints);
  double largest = -HUGE_VAL;
  for (std::size_t k = 0; k < numPoints; ++k) {
    const double e = low + (high - low) * static_cast<double>(k) /
                             static_cast<double>(numPoints - 1);
    alphas[k] = rho * std::exp(e);
    logDensity[k] = -a * std::log1p(std::exp(-e)) -
                    b * std::log1p(std::exp(e)) + logLikelihood(alphas[k]);
    largest = std::max(largest, logDensity[k]);
  }
  double total = 0.0;
  std::vector<double> means(values.size(), 0.0);
  for (std::size_t k = 0; k < numPoints; ++k) {
    const double weight = std::exp(logDensity[k] - largest);
    total += weight;
    for (std::size_t m = 0; m < values.size(); ++m)
      means[m] += weight * values[m](alphas[k]);
  }
  for (double& mean : means) mean /= total;
  return means;
}

DartPrior dartOn(std::size_t numPredictors, double rho) {
  DartPrior dart;
  dart.rho = rho;
  dart.initialize(numPredictors);
  return dart;
}

// Seven columns: 0, 1 and 4 yes/no, 2 and 5 of many cuts, 3 constant, 6 in no
// block. Trees 0 to 2 are of the block {0, 1, 2, 3}, 3 and 4 of {4, 5}.
struct TwoBlocks {
  static constexpr std::size_t n = 240, p = 7;
  std::vector<double> x, y;
  ColumnStore store;
  std::vector<std::uint8_t> masks;
  std::vector<Tree> trees;

  TwoBlocks() : x(n * p), y(n, 0.0) {
    for (std::size_t i = 0; i < n; ++i) {
      x[i] = static_cast<double>(i % 2);
      x[i + n] = static_cast<double>(i / 2 % 2);
      x[i + 2 * n] = static_cast<double>(i);
      x[i + 3 * n] = 7.0;
      x[i + 4 * n] = static_cast<double>(i / 4 % 2);
      x[i + 5 * n] = static_cast<double>(n - i);
      x[i + 6 * n] = static_cast<double>(i % 17);
    }
    built(store.build(x.data(), n, p, 10));
    masks = {1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0};
    for (std::size_t t = 0; t < 5; ++t) {
      trees.emplace_back();
      trees[t].initialize(n);
      trees[t].setColumnMask(masks.data() + (t < 3 ? 0 : p));
    }
  }

  /// Splits a leaf of tree \p t on column \p j at cut \p cut; its left child.
  std::int32_t split(std::size_t t, std::int32_t node, std::int32_t j,
                     std::int32_t cut) {
    Rule rule;
    rule.variableIndex = j;
    rule.setSplitIndex(cut);
    trees[t].splitLeaf(node, rule);
    return trees[t].at(node).leftChild;
  }

  /// Block 1: seven splits, of which one had column 2 alone to choose and three
  /// lacked column 0. Block 2: four, one of which had column 5 alone.
  void grow() {
    const std::int32_t left = split(0, 0, 0, 0);
    const std::int32_t below = split(0, left, 1, 0);
    split(0, below, 2, 3);
    split(0, left + 1, 2, 5);
    split(1, split(1, 0, 2, 3), 0, 0);
    split(2, split(2, 0, 0, 0), 1, 0);
    split(3, split(3, 0, 4, 0), 5, 4);
    split(4, split(4, 0, 5, 4), 4, 0);
  }
};

void testTally() {
  TwoBlocks held;
  held.grow();
  DartSplits splits;
  splits.tally(held.store, held.trees);
  check(splits.groups.size() == 2 &&
          splits.columns == std::vector<std::int32_t>{0, 1, 2, 4, 5},
        "tally: a group a block, of the columns that can split");
  check(splits.counts == std::vector<std::uint32_t>{3, 2, 2, 0, 2, 1, 0},
        "tally: a split with one column left is counted nowhere");
  check(splits.groups[0].numWhole == 4 && splits.groups[1].numWhole == 3,
        "tally: the splits at which every column was available");
  check(splits.shorts.size() == 1 && splits.shorts[0].group == 0 &&
          splits.shorts[0].count == 3 &&
          splits.unavailable[splits.shorts[0].first] == 0 &&
          splits.unavailableOf(splits.shorts[0]).size() == 1,
        "tally: splits that lack the same columns are one entry");

  // max.order = 2: below a split on one column and one on another only those
  // two are left, and below the root every column is
  InteractionConstraint pairs;
  pairs.build(TwoBlocks::p, 2, nullptr, 0);
  TwoBlocks capped;
  for (Tree& tree : capped.trees) {
    tree.setColumnMask(nullptr);
    tree.setInteractionConstraint(&pairs);
  }
  const std::int32_t left = capped.split(0, 0, 2, 5);
  const std::int32_t below = capped.split(0, left, 5, 6);
  capped.split(0, below, 2, 2);
  splits.tally(capped.store, capped.trees);
  check(splits.groups.size() == 1 && splits.columns.size() == 6 &&
          splits.groups[0].numWhole == 2 && splits.shorts.size() == 1 &&
          std::ranges::equal(splits.unavailableOf(splits.shorts[0]),
                             std::vector<std::size_t>{0, 1, 3, 5}),
        "tally: a column an interaction constraint bars is not available");
  printf("ok: the splits the draw of the weights reads\n");
}

// The draw on the trees above, alpha drawn at a given rho. In each block every
// short split lacks one column, so the weights integrate out in closed form.
void testHeldTrees() {
  TwoBlocks held;
  held.grow();
  DartSplits splits;
  splits.tally(held.store, held.trees);
  const double q = 7.0, rho = 3.0;
  const auto logLikelihood = [&](double alpha) {
    const double k = alpha / q;
    return sumOfLogs(k, 3) + 2.0 * sumOfLogs(k, 2) -
           sumOfLogs(2.0 * k + 1.0, 3) - sumOfLogs(3.0 * k, 4) +
           sumOfLogs(k, 2) + sumOfLogs(k, 1) - sumOfLogs(2.0 * k, 3);
  };
  const auto lambda = [&](double alpha) { return alpha / (alpha + rho); };
  // the weights relative to their block's sum, apart from its share of all
  const std::vector<double> truth = meansOverAlpha(
    0.5, 1.0, rho, logLikelihood,
    {lambda,
     [&](double alpha) {
       const double k = alpha / q;
       return 3.0 / 7.0 * (k + 3.0) / (3.0 * k + 4.0);
     },
     [&](double alpha) {
       const double k = alpha / q;
       return 2.0 / 7.0 * (k + 2.0) / (2.0 * k + 3.0);
     },
     [&](double alpha) {
       const double k = alpha / q;
       return lambda(alpha) * (k + 1.0) / (7.0 * (7.0 * k + 1.0));
     },
     [&](double alpha) {
       const double k = alpha / q;
       return lambda(alpha) * 2.0 * (2.0 * k + 1.0) / (7.0 * (7.0 * k + 1.0));
     }});
  OwnedRng own(71u);
  DartPrior dart = dartOn(TwoBlocks::p, rho);
  const std::vector<double>& s = dart.probabilities;
  const double z = largestZ(400000, truth, [&](double* out) {
    dart.update(own.rng, splits);
    const double l = lambda(dart.alpha), block = s[4] + s[5];
    out[0] = l;
    out[1] = s[0];
    out[2] = s[4];
    out[3] = l * s[3] * s[3];
    out[4] = l * block * block;
  });
  check(z < 4.5, "held trees: two blocks, a constant column and short splits");
  printf("ok: the weights and alpha on held trees (largest z %.1f)\n", z);
}

// Short splits that lack different columns, alpha held, against quadrature
// over the three weights.
void testHeldAlpha() {
  DartSplits splits;
  splits.columns = {0, 1, 2};
  splits.groups = {{0, 0, 3, 2}};
  splits.unavailable = {0, 1, 2};
  splits.shorts = {{0, 6, 0, 1}, {0, 1, 1, 2}, {0, 3, 2, 3}};
  splits.counts = {4, 5, 3};
  const double kappa = 0.7;
  std::vector<double> truth(4, 0.0);
  double total = 0.0;
  const std::size_t m = 1500;
  for (std::size_t i = 0; i < m; ++i)
    for (std::size_t j = 0; j < m; ++j) {
      const double a = (static_cast<double>(i) + 0.5) / m;
      const double b = (static_cast<double>(j) + 0.5) / m;
      const double s0 = a, s1 = (1.0 - a) * b, s2 = (1.0 - a) * (1.0 - b);
      const double density =
        std::pow(s0, kappa + 3.0) * std::pow(s1, kappa + 4.0) *
        std::pow(s2, kappa + 2.0) * std::pow(1.0 - s0, -6.0) /
        (1.0 - s1) * std::pow(1.0 - s2, -3.0) * (1.0 - a);
      total += density;
      truth[0] += density * s0;
      truth[1] += density * s1;
      truth[2] += density * s0 * s0;
      truth[3] += density * s1 * s2;
    }
  for (double& mean : truth) mean /= total;
  OwnedRng own(72u);
  DartPrior dart;
  dart.alpha = 3.0 * kappa;
  dart.updateAlpha = false;
  dart.initialize(3);
  const std::vector<double>& s = dart.probabilities;
  const double z = largestZ(400000, truth, [&](double* out) {
    dart.update(own.rng, splits);
    out[0] = s[0];
    out[1] = s[1];
    out[2] = s[0] * s[0];
    out[3] = s[1] * s[2];
  });
  check(z < 4.5 && dart.alpha == 3.0 * kappa,
        "held alpha: splits that lack different columns");
  printf("ok: the weights at a held alpha (largest z %.1f)\n", z);
}

// One column takes nearly every split and the short splits lack it, so that
// what the others weigh together, and the rates of the short splits that do not
// lack a column, are lost beside the whole. Given the splits each column's share
// of what the ones before it leave is Beta, apart from the others; a repetition
// starts at a draw of them, and one update must leave it there.
void testDominantColumn() {
  const std::size_t p = 5;
  const double kappa = 0.02;
  DartSplits splits;
  splits.columns = {0, 1, 2, 3, 4};
  splits.groups = {{0, 0, p, 40}};
  splits.unavailable = {0, 0, 1};
  splits.shorts = {{0, 6, 0, 1}, {0, 2, 1, 3}};
  splits.counts = {40, 6, 2, 0, 0};
  OwnedRng own(79u);
  DartPrior dart;
  dart.alpha = kappa * p;
  dart.updateAlpha = false;
  dart.initialize(p);
  std::vector<double> start(p);
  // the weight of column 0, and column 1's share of what it leaves
  const std::vector<double> truth = {(kappa + 40.0) / (5.0 * kappa + 40.0),
                                     (kappa + 6.0) / (4.0 * kappa + 6.0)};
  const double z = largestZ(200000, truth, [&](double* out) {
    double logLeft = 0.0;
    for (std::size_t j = 0; j + 1 < p; ++j) {
      const double logA = drawLogGamma(own.rng, kappa + splits.counts[j]);
      const double logB = drawLogGamma(
        own.rng, kappa * static_cast<double>(p - 1 - j));
      const double logBoth = std::max(logA, logB) +
        std::log1p(std::exp(-std::fabs(logA - logB)));
      start[j] = logLeft + logA - logBoth;
      logLeft += logB - logBoth;
    }
    start[p - 1] = logLeft;
    dart.installLogWeights(start);
    dart.update(own.rng, splits);
    double others = 0.0;
    for (std::size_t j = 1; j < p; ++j)
      others += std::exp(dart.logWeights[j] - dart.logWeights[1]);
    out[0] = dart.probabilities[0];
    out[1] = 1.0 / others;
  });
  check(z < 4.5, "one column takes nearly every split");
  printf("ok: one column takes nearly every split (largest z %.1f)\n", z);
}

// With 1,000 columns, few in use, most weights are below what a double holds.
// Without a short split alpha is drawn from the counts alone; with 40 that lack
// column 0 it is drawn from the logs of the weights besides.
void testManyColumns() {
  const std::size_t p = 1000;
  double largest = 0.0;
  for (const std::uint32_t numShort : {0u, 40u}) {
    DartSplits splits;
    splits.columns.resize(p);
    std::iota(splits.columns.begin(), splits.columns.end(), 0);
    splits.groups = {{0, 0, p, 100 - numShort}};
    if (numShort > 0) {
      splits.unavailable = {0};
      splits.shorts = {{0, numShort, 0, 1}};
    }
    splits.counts.assign(p, 0);
    const int counts[] = {55, 30, 10, 4, 1};
    for (std::size_t j = 0; j < 5; ++j)
      splits.counts[j] = static_cast<std::uint32_t>(counts[j]);
    const double P = static_cast<double>(p), S = static_cast<double>(numShort);
    const auto logLikelihood = [&](double alpha) {
      const double k = alpha / P;
      const int s = static_cast<int>(numShort);
      double sum = -sumOfLogs(alpha, 100 - s) - sumOfLogs(alpha - k + 45.0 - S, s);
      for (int count : counts) sum += sumOfLogs(k, count);
      return sum;
    };
    const std::vector<double> truth = meansOverAlpha(
      0.5, 1.0, P, logLikelihood,
      {[](double alpha) { return alpha; },
       [&](double alpha) {
         return (alpha / P + 55.0) / (alpha + 100.0 - S);
       }});
    OwnedRng own(73u + numShort);
    DartPrior dart = dartOn(p, 0.0);
    bool finite = true;
    std::size_t numZero = 0;
    const double z = largestZ(20000, truth, [&](double* out) {
      dart.update(own.rng, splits);
      out[0] = dart.alpha;
      out[1] = dart.probabilities[0];
      for (std::size_t j = 0; j < p; ++j) {
        finite = finite && std::isfinite(dart.logWeights[j]);
        numZero += dart.probabilities[j] == 0.0 ? 1 : 0;
      }
    });
    check(z < 4.5, "1,000 columns: alpha and the weight of the column most used");
    check(finite && numZero > 0,
          "1,000 columns: a weight that is 0 in a double has a finite log");
    largest = worseOf(largest, z);
  }
  printf("ok: the draw at 1,000 columns (largest z %.1f)\n", largest);
}

// Small a puts nearly all weight on one column and leaves the logs finite; the
// grid stays within its bounds.
void testGridBounds() {
  OwnedRng own(74u);
  bool finite = true, within = true;
  for (const std::array<double, 2>& ab :
       {std::array<double, 2>{0.001, 1.0}, {0.02, 1.0}, {0.5, 0.01}}) {
    DartPrior dart;
    dart.betaA = ab[0];
    dart.betaB = ab[1];
    dart.initialize(20);
    for (int i = 0; i < 2000; ++i) {
      dart.drawFromPrior(own.rng);
      double sum = 0.0;
      for (std::size_t j = 0; j < 20; ++j) {
        finite = finite && std::isfinite(dart.logWeights[j]);
        sum += dart.probabilities[j];
      }
      finite = finite && std::fabs(sum - 1.0) < 1e-12;
      const double kappa = dart.alpha / 20.0;
      within = within && kappa > 0.99e-300 && kappa < 1.01e24;
    }
  }
  check(finite && within, "the grid's ends: every weight's log is finite");
  printf("ok: alpha at the ends of its grid\n");
}

void testLogGammas() {
  // log Gamma(x + n) - log Gamma(x) is the sum of log(x + i), i < n
  double worst = 0.0;
  for (double x : {1e-300, 1e-8, 0.3, 7.4, 7.6, 40.0, 999.0, 1001.0, 1e5, 1e8,
                   1e13, 1e20})
    for (int n : {1, 2, 17, 300, 30000}) {
      const double sum = sumOfLogs(x, n);
      const double error =
        std::fabs(logGammaRise(x, static_cast<double>(n)) - sum);
      worst = worseOf(worst, error / (1.0 + 1e-3 * std::fabs(sum)));
    }
  check(worst < 1e-10, "log gammas: the rise is a sum of logs");

  // u weights (1 + d_j) / u, the d_j adding to 0: the kernel's fall from that
  // of equal weights is x times the sum of log(1 + d_j), however the weights'
  // sum was rounded
  double worstFall = 0.0;
  for (std::size_t half : {std::size_t{1}, std::size_t{50}, std::size_t{5000}})
    for (double x : {0.01, 7.4, 7.6, 1500.0, 1e8}) {
      const std::size_t u = 2 * half;
      std::vector<std::int32_t> columns(u);
      std::iota(columns.begin(), columns.end(), 0);
      CarriedSum fall;
      std::vector<double> equal(u), uneven(u);
      for (std::size_t j = 0; j < half; ++j) {
        const double d = static_cast<double>(j % 7 + 1) / (8.0 * std::sqrt(x + 1.0));
        for (std::size_t side : {std::size_t{0}, std::size_t{1}}) {
          const double grown = std::log1p(side == 0 ? d : -d);
          fall.add(x * grown);
          uneven[2 * j + side] =
            grown - std::log(static_cast<double>(u)) + 2e-16;
          equal[2 * j + side] = -std::log(static_cast<double>(u));
        }
      }
      const double kernels =
        DirichletKernel(spanOf(columns), uneven).at(x) -
        DirichletKernel(spanOf(columns), equal).at(x);
      worstFall = worseOf(worstFall, std::fabs(kernels - fall.value()));
    }
  check(worstFall < 1e-6, "log gammas: the kernel's dependence on the weights");
  // its constant, where lgamma is exact enough to stand by itself
  double worstLevel = 0.0;
  for (double x : {7.6, 20.0, 100.0}) {
    const std::vector<std::int32_t> columns = {0, 1, 2, 3, 4};
    const std::vector<double> logWeights = {std::log(0.1), std::log(0.15),
                                            std::log(0.2), std::log(0.25),
                                            std::log(0.3)};
    const double direct =
      std::lgamma(5.0 * x) - 5.0 * std::lgamma(x) +
      x * std::accumulate(logWeights.begin(), logWeights.end(), 0.0);
    worstLevel = worseOf(worstLevel, std::fabs(
      DirichletKernel(spanOf(columns), logWeights).at(x) +
        DirichletKernel::constantAt(5.0, x, std::lgamma(x)) - direct));
  }
  check(worstLevel < 1e-10, "log gammas: the kernel's level");
  printf("ok: log gammas (worst rise %.1e, kernel %.1e and %.1e)\n", worst,
         worstFall, worstLevel);
}

// Weights that are 0 in a double, all of them at a node, are told apart by
// their logs: each reader gives what it gives for the same weights times e^L,
// which a double holds.
void testWeightsBelowDoubles() {
  const std::size_t n = 200, p = 3;
  std::vector<double> x(n * p), y(n);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i * 37 % n);
    x[i + n] = static_cast<double>(i * 53 % n);
    x[i + 2 * n] = static_cast<double>(i % 2);
    y[i] = std::sin(0.05 * x[i]) + 0.01 * x[i + n];
  }
  ColumnStore store;
  built(store.build(x.data(), n, p, 6));
  const std::vector<double> held = {-1.0, -2.0, -0.5};
  std::vector<double> small(held), heldWeights(p), smallWeights(p);
  // column 2 weighs nearly everything until a rule on it uses it up
  for (std::size_t j = 0; j < 2; ++j) small[j] -= 5000.0;
  for (std::size_t j = 0; j < p; ++j) {
    heldWeights[j] = std::exp(held[j]);
    smallWeights[j] = std::exp(small[j]);
  }
  CGMTreePrior ordinary, tiny;
  ordinary.splitProbabilities = heldWeights.data();
  ordinary.logSplitWeights = held.data();
  tiny.splitProbabilities = smallWeights.data();
  tiny.logSplitWeights = small.data();
  check(smallWeights[0] == 0.0 && smallWeights[1] == 0.0,
        "small weights: both are 0 in a double");

  RowedTree tree;
  tree.initialize(n);
  Rule rule;
  rule.variableIndex = 2;
  rule.setSplitIndex(0);
  tree.birth(store, 0, rule, y.data(), nullptr);
  const std::int32_t left = tree.at(0).leftChild;
  rule.variableIndex = 1;
  rule.setSplitIndex(2);
  tree.birth(store, left, rule, y.data(), nullptr);

  // the draw of a column
  OwnedRng own(75u), twin(75u);
  bool sameColumn = true;
  std::size_t numFirst = 0;
  for (int i = 0; i < 4000; ++i) {
    const std::int32_t j =
      tiny.drawSplitVariable(tree, store, own.rng, left + 1);
    sameColumn = sameColumn &&
      j == ordinary.drawSplitVariable(tree, store, twin.rng, left + 1);
    numFirst += j == 0 ? 1 : 0;
  }
  const double share = 1.0 / (1.0 + std::exp(-1.0));
  check(sameColumn && std::fabs(static_cast<double>(numFirst) / 4000.0 -
                                share) < 0.035,
        "small weights: a column is drawn by the ratio of the weights");
  // the score of one
  check(std::fabs(tiny.splitVariableLogProbability(tree, store, left) -
                  std::log(1.0 - share)) < 1e-12,
        "small weights: the log probability of a split's column");

  // the draw among all rules of a node, column by column
  const ConstantGaussianLeaf leaf{0.5};
  MoveScratch scratch;
  std::vector<double> scores[2];
  const CGMTreePrior* priors[] = {&ordinary, &tiny};
  for (int which = 0; which < 2; ++which) {
    MoveContext ctx{store, *priors[which], 0.0, 0.0, 0.0, 1.0, 0.5,
                    nullptr, 2.0, scratch};
    enumerateNogRuleNeighborhood(ctx, leaf, tree, left,
                                 tree.rowsUnder(left).data(), y.data(), 0.9);
    for (const NogRuleCandidate& candidate : scratch.candidates)
      scores[which].push_back(candidate.logWeight);
  }
  double worst = scores[0].empty() || scores[0].size() != scores[1].size()
                   ? HUGE_VAL : 0.0;
  for (std::size_t i = 0; i < scores[0].size() && std::isfinite(worst); ++i)
    worst = worseOf(worst, std::fabs(scores[0][i] - scores[1][i]));
  check(worst < 1e-9, "small weights: the score of every rule of a node");

  // growing below a node from its rows
  std::vector<int> grown[2];
  for (int which = 0; which < 2; ++which) {
    ext_rng_setSeed(own.rng, 76u);
    RowedTree start;
    start.initialize(n);
    rule.variableIndex = 2;
    rule.setSplitIndex(0);
    start.birth(store, 0, rule, y.data(), nullptr);
    MappedRows& rows = start.rows();
    const std::int32_t child = start.at(0).leftChild;
    rows.choose(start, child);
    index_t* const members = rows.split(store, start);
    GrowScratch growScratch;
    growTreeFromRoot(store, *priors[which], leaf, own.rng, start, child,
                     members, rowScratch(n).spare(), y.data(), nullptr, 2.0,
                     0.2, growScratch);
    for (const Node& node : start.nodes)
      if (!node.isBottom()) {
        grown[which].push_back(node.rule.variableIndex);
        grown[which].push_back(node.rule.splitIndex());
      }
  }
  check(grown[0].size() > 4 && grown[0] == grown[1],
        "small weights: a tree grown from its rows");
  printf("ok: weights a double holds as 0\n");
}

} // namespace

void runDartTests() {
  testTally();
  testHeldTrees();
  testHeldAlpha();
  testDominantColumn();
  testManyColumns();
  testGridBounds();
  testLogGammas();
  testWeightsBelowDoubles();
}
