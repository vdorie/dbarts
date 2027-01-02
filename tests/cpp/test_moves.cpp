#include "common.hpp"

#include <algorithm>
#include <array>
#include <numbers>

static void testLogisticMutation(ext_rng* rng) {
  const size_t n = 200, n2 = 260;
  std::vector<double> x, f;
  makeMutationData(x, f, n);
  std::vector<double> y(n);
  for (size_t i = 0; i < n; ++i)
    y[i] = runif01() < 1.0 / (1.0 + std::exp(-f[i])) ? 1.0 : 0.0;

  SamplerOptions options;
  options.numTrees = 25;
  options.nodeScale = 3.0;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                         ResponseFamily::logistic, 1.0, 3.0, 1.0, options,
                         &rng);
  Results empty;
  sampler.run(50, 0, empty);

  // transactional predictor swap under per-iteration weights
  std::vector<double> xCopy(x);
  check(sampler.setPredictor(xCopy.data(), false, false) ==
          PredictorUpdateResult::accepted,
        "logistic identity setPredictor accepted");

  // whole-data replacement with a resize
  std::vector<double> x2, f2;
  makeMutationData(x2, f2, n2);
  std::vector<double> y2(n2);
  for (size_t i = 0; i < n2; ++i)
    y2[i] = runif01() < 1.0 / (1.0 + std::exp(-f2[i])) ? 1.0 : 0.0;
  check(sampler.setData(x2.data(), y2.data(), n2, nullptr, nullptr, nullptr,
                        0),
        "logistic setData ingests the replacement");
  check(sampler.numObservations() == n2, "logistic setData resizes");

  bool occupied = true;
  for (size_t t = 0; t < 25; ++t)
    occupied &= sampler.chain(0).tree(t).bottomNodesAreOccupied();
  check(occupied, "logistic setData leaves no empty leaves");

  std::vector<double> trainingFits(n2 * 5);
  Results results;
  results.trainingFits = trainingFits.data();
  sampler.run(0, 5, results);
  bool finite = true;
  for (double v : trainingFits) finite &= std::isfinite(v);
  check(finite, "logistic sampler runs after mutation");

  printf("ok: logistic mutation\n");
}

static void testDartUpdate(ext_rng* rng) {
  const size_t p = 4;
  DartPrior dart;
  dart.alpha = 2.0;
  dart.updateAlpha = false;
  dart.initialize(p);

  const std::vector<std::uint32_t> counts = {10, 5, 0, 1};
  double totalCount = 16.0;
  DartSplits splits;
  splits.columns = {0, 1, 2, 3};
  splits.groups = {{0, 0, p, 16}};
  splits.counts = counts;

  // s | counts ~ Dirichlet(alpha/p + m); independent draws given fixed counts
  const int numDraws = 50000;
  double sums[p] = {0.0, 0.0, 0.0, 0.0};
  for (int i = 0; i < numDraws; ++i) {
    dart.update(rng, splits);
    for (size_t j = 0; j < p; ++j) sums[j] += dart.probabilities[j];
  }
  for (size_t j = 0; j < p; ++j) {
    double expected = (dart.alpha / (double) p + (double) counts[j]) /
                      (dart.alpha + totalCount);
    checkNear(sums[j] / numDraws, expected, 0.01, "dart dirichlet mean");
  }

  // with alpha updates on, concentrated counts should drive alpha down
  DartPrior adaptive;
  adaptive.updateAlpha = true;
  adaptive.initialize(20);
  DartSplits sparse;
  for (int32_t j = 0; j < 20; ++j) sparse.columns.push_back(j);
  sparse.groups = {{0, 0, 20, 75}};
  sparse.counts.assign(20, 0);
  sparse.counts[0] = 40;
  sparse.counts[1] = 35;
  double alphaSum = 0.0;
  for (int i = 0; i < 2000; ++i) {
    adaptive.update(rng, sparse);
    alphaSum += adaptive.alpha;
  }
  check(alphaSum / 2000.0 < 5.0, "dart alpha adapts downward under sparsity");

  printf("ok: dart updates\n");
}

/// The regularized incomplete beta function I_x(a, b), by the Lentz
/// continued fraction on the side of the mean where it converges fast.
static double regularizedIncompleteBeta(double x, double a, double b) {
  if (x <= 0.0) return 0.0;
  if (x >= 1.0) return 1.0;
  auto fraction = [](double x, double a, double b) {
    const double tiny = 1e-300;
    double c = 1.0, d = 1.0 - (a + b) * x / (a + 1.0);
    if (std::fabs(d) < tiny) d = tiny;
    d = 1.0 / d;
    double h = d;
    for (int m = 1; m < 10000; ++m) {
      double m2 = 2.0 * m;
      double an = m * (b - m) * x / ((a + m2 - 1.0) * (a + m2));
      d = 1.0 + an * d;
      if (std::fabs(d) < tiny) d = tiny;
      c = 1.0 + an / c;
      if (std::fabs(c) < tiny) c = tiny;
      d = 1.0 / d;
      h *= d * c;
      an = -(a + m) * (a + b + m) * x / ((a + m2) * (a + m2 + 1.0));
      d = 1.0 + an * d;
      if (std::fabs(d) < tiny) d = tiny;
      c = 1.0 + an / c;
      if (std::fabs(c) < tiny) c = tiny;
      d = 1.0 / d;
      double delta = d * c;
      h *= delta;
      if (std::fabs(delta - 1.0) < 1e-15) break;
    }
    return h;
  };
  double front = std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) +
                          a * std::log(x) + b * std::log1p(-x));
  if (x < (a + 1.0) / (a + b + 2.0)) return front * fraction(x, a, b) / a;
  return 1.0 - front * fraction(1.0 - x, b, a) / b;
}

/// sqrt(N) times the KS distance of a sample from a continuous CDF.
template <typename F>
static double scaledKs(std::vector<double> sample, const F& cdf) {
  std::sort(sample.begin(), sample.end());
  double n = static_cast<double>(sample.size()), worst = 0.0;
  for (size_t j = 0; j < sample.size(); ++j) {
    double value = cdf(sample[j]);
    worst = std::max(worst, std::max(static_cast<double>(j + 1) / n - value,
                                     value - static_cast<double>(j) / n));
  }
  return worst * std::sqrt(n);
}

// the asymptotic KS bound on sqrt(N) D at p = 1e-3
constexpr double ksBound1e3 = 1.95;

// DartPrior::drawFromPrior draws from the stated prior: s_1 at a fixed alpha
// is Beta(alpha / p, alpha (1 - 1 / p)); a drawn alpha follows the Beta(a, b)
// prior on lambda and s is drawn at it; a mask zeroes its columns and lays the
// Dirichlet over the rest; the delay count is left alone. The skip-the-draw
// mutant leaves s at 1 / p, which every KS here refuses.
static void testDartDrawFromPrior() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 60817u);
  const size_t p = 5, numDraws = 20000;

  DartPrior fixed;
  fixed.alpha = 2.0;
  fixed.updateAlpha = false;
  fixed.initialize(p);
  std::vector<double> first(numDraws);
  bool simplex = true;
  for (size_t i = 0; i < numDraws; ++i) {
    fixed.drawFromPrior(rng);
    double sum = 0.0;
    for (double s : fixed.probabilities) sum += s;
    simplex = simplex && std::fabs(sum - 1.0) < 1e-12;
    first[i] = fixed.probabilities[0];
  }
  double fixedKs = scaledKs(first, [&](double v) {
    return regularizedIncompleteBeta(v, 2.0 / p, 2.0 * (1.0 - 1.0 / p));
  });
  check(simplex && fixed.alpha == 2.0 && fixedKs < ksBound1e3,
        "dart prior draw: s_1 is Beta(alpha / p, alpha (1 - 1 / p)) at a fixed "
        "alpha");

  DartPrior drawn;
  drawn.updateAlpha = true;
  drawn.initialize(p);
  // under a = 1/2 and b = 1, P(lambda < l) = sqrt(l)
  const double rho = static_cast<double>(p);
  double expectedSquare = 0.0;
  const int numPoints = 20000;
  for (int i = 0; i < numPoints; ++i) {
    const double root = (i + 0.5) / numPoints, lambda = root * root;
    const double alpha = lambda * rho / (1.0 - lambda);
    expectedSquare += (1.0 / rho) * (alpha / rho + 1.0) / (alpha + 1.0) /
                      numPoints;
  }
  std::vector<double> lambdas(numDraws);
  double sumSquare = 0.0, sumFourth = 0.0;
  for (size_t i = 0; i < numDraws; ++i) {
    drawn.drawFromPrior(rng);
    lambdas[i] = drawn.alpha / (drawn.alpha + rho);
    double square = drawn.probabilities[0] * drawn.probabilities[0];
    sumSquare += square;
    sumFourth += square * square;
  }
  // a step of the grid, 0.055 in log alpha, holds at most 0.011 of the prior
  const double alphaKs =
    scaledKs(lambdas, [](double v) { return std::sqrt(v); });
  double meanSquare = sumSquare / numDraws;
  double squareSe =
    std::sqrt((sumFourth / numDraws - meanSquare * meanSquare) / numDraws);
  check(alphaKs < ksBound1e3 + 0.006 * std::sqrt(static_cast<double>(numDraws)),
        "dart prior draw: lambda is Beta(a, b)");
  check(std::fabs(meanSquare - expectedSquare) < 4.5 * squareSe,
        "dart prior draw: E[s_1^2] is its grid average, s drawn at the "
        "drawn alpha");

  const std::uint8_t mask[p] = {1, 0, 1, 1, 0};
  DartPrior masked;
  masked.alpha = 2.0;
  masked.updateAlpha = false;
  masked.updateDelay = 7;
  masked.initialize(p, mask);
  masked.setNumUpdatesSkipped(3);
  bool excludedZero = true;
  for (size_t i = 0; i < numDraws; ++i) {
    masked.drawFromPrior(rng);
    excludedZero = excludedZero && masked.probabilities[1] == 0.0 &&
                   masked.probabilities[4] == 0.0;
    first[i] = masked.probabilities[0];
  }
  double maskedKs = scaledKs(first, [&](double v) {
    return regularizedIncompleteBeta(v, 2.0 / 3.0, 2.0 * (1.0 - 1.0 / 3.0));
  });
  check(excludedZero && maskedKs < ksBound1e3,
        "dart prior draw: a mask's columns are 0 and the rest Dirichlet over "
        "their count");
  check(masked.numUpdatesSkipped() == 3,
        "dart prior draw: the count of updates skipped is left alone");

  ext_rng_destroy(rng);
  printf("ok: dart prior draw (KS %.2f fixed, %.2f masked, %.2f alpha; "
         "E[s_1^2] %.4f against %.4f)\n",
         fixedKs, maskedKs, alphaKs, meanSquare, expectedSquare);
}

// Chain::sampleHyperparametersFromPrior: k from its prior in closed form
// (k = scale chi_df, and under a half-t prior scale / |T_df|), nothing drawn where nothing carries a prior, the
// improper and amplitude refusals before any draw, and under DART the joint
// draw of the weights and trees, accepted or exhausted, leaving the chain a
// state the sampler holds, and the same draws however the attempts are divided
// into calls.
static void testHyperparametersFromPrior() {
  std::uint64_t savedRngState = rngState;
  const size_t n = 60;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 24680u);
  Results empty;

  auto makeOn = [&](ext_rng*& stream, SamplerOptions options,
                    const std::vector<double>& xs, size_t p) {
    return std::make_unique<ConstantLeafSampler>(
      xs.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
      1.0, 3.0, 0.37804942330213542, options, &stream);
  };
  auto make = [&](SamplerOptions options, const std::vector<double>& xs,
                  size_t p) { return makeOn(rng, options, xs, p); };

  for (bool halfT : {false, true}) {
    SamplerOptions options;
    options.numTrees = 10;
    options.updateK = true;
    options.kHyperprior = {1.5, 2.0, halfT};
    std::unique_ptr<ConstantLeafSampler> sampler = make(options, x, 2);
    const size_t numDraws = 20000;
    std::vector<double> ks(numDraws);
    bool installed = true, nothingElse = true;
    for (size_t i = 0; i < numDraws; ++i) {
      PriorHyperparameterDraw draw = sampler->sampleHyperparametersFromPrior(0);
      ks[i] = draw.k[0];
      installed = installed && TestPeer::forestK(sampler->chain(0)) == ks[i];
      nothingElse = nothingElse && !draw.forestsDrawn &&
                    draw.forestAttempts == 0 && std::isnan(draw.residualDf) &&
                    std::isnan(draw.shape) && draw.thresholds.empty() &&
                    draw.splitProbabilities.empty();
    }
    const double probabilities[5] = {0.05, 0.25, 0.5, 0.75, 0.95};
    bool quantilesHold = true;
    double worst = 0.0;
    for (double prob : probabilities) {
      double quantile = 2.0 *
        (halfT ? 1.0 / ext_quantileOfStudentT(1.0 - 0.5 * prob, 1.5)
               : std::sqrt(ext_quantileOfChiSquared(prob, 1.5)));
      double below = 0.0;
      for (double k : ks) below += k <= quantile ? 1.0 : 0.0;
      double z = (below / numDraws - prob) /
                 std::sqrt(prob * (1.0 - prob) / numDraws);
      worst = std::max(worst, std::fabs(z));
      quantilesHold = quantilesHold && std::fabs(z) < 4.5;
    }
    check(installed && nothingElse,
          "prior hyperparameters: k is installed, and nothing else is drawn on "
          "a gaussian forest");
    check(quantilesHold,
          "prior hyperparameters: k's quantiles are its prior's");
    printf("ok: prior k draws, %s (worst quantile z %.2f)\n",
           halfT ? "half-t" : "chi", worst);
  }

  {
    SamplerOptions options;
    options.numTrees = 10;
    std::unique_ptr<ConstantLeafSampler> sampler = make(options, x, 2);
    sampler->run(5, 0, empty);
    double k = TestPeer::forestK(sampler->chain(0));
    ext_rng* reference = cloneRng(rng);
    PriorHyperparameterDraw draw = sampler->sampleHyperparametersFromPrior(50);
    check(rngStreamsAgree(reference, rng) && draw.k.size() == 1 &&
            draw.k[0] == k && TestPeer::forestK(sampler->chain(0)) == k &&
            !draw.forestsDrawn && draw.forestAttempts == 0,
          "prior hyperparameters: a fixed k draws nothing and reports k");
    ext_rng_destroy(reference);
  }

  {
    SamplerOptions options;
    options.numTrees = 10;
    options.updateK = true;
    options.kHyperprior.degreesOfFreedom = 3.0;
    options.kHyperprior.scale = HUGE_VAL;
    std::unique_ptr<ConstantLeafSampler> sampler = make(options, x, 2);
    ext_rng* reference = cloneRng(rng);
    bool refused = false;
    try {
      sampler->sampleHyperparametersFromPrior(0);
    } catch (const std::invalid_argument& e) {
      refused = std::string(e.what()) ==
                "a k prior with an infinite scale has no prior draws";
    }
    check(refused && rngStreamsAgree(reference, rng),
          "prior hyperparameters: an infinite-scale k prior is refused before "
          "any draw");
    ext_rng_destroy(reference);
  }

  {
    std::vector<double> z(n), offset(n, 0.0), yBinary(n);
    for (size_t i = 0; i < n; ++i) {
      z[i] = i % 2 == 0 ? 1.0 : 0.0;
      yBinary[i] = y[i] > 0.0 ? 1.0 : 0.0;
    }
    SamplerOptions options;
    options.nodeScale = 3.0;
    AmplitudeSpec spec;
    spec.family = ResponseFamily::probit;
    spec.mu.numTrees = 10;
    spec.tau.numTrees = 4;
    spec.z = z.data();
    ConstantLeafSampler twoForests(x.data(), yBinary.data(), n, 2, nullptr,
                                   offset.data(), 1.0, 3.0, 1.0, options, spec,
                                   &rng);
    ext_rng* reference = cloneRng(rng);
    bool refused = false;
    try {
      twoForests.sampleHyperparametersFromPrior(10);
    } catch (const std::invalid_argument& e) {
      refused = std::string(e.what()) ==
                "the prior draw of a model of several forests is not built";
    }
    check(refused && rngStreamsAgree(reference, rng),
          "prior hyperparameters: an amplitude-combined chain is refused "
          "before any draw");
    ext_rng_destroy(reference);
  }

  // under DART: every tree a draw the sampler holds, zero totals and leaves,
  // the weights reported the chain's own; then a sweep runs from it
  auto heldAsPrior = [&](ConstantLeafSampler& sampler) {
    const Chain<ConstantGaussianLeaf>& chain = sampler.chain(0);
    bool held = true;
    for (size_t t = 0; t < chain.numTrees(); ++t)
      held = held && chain.tree(t).bottomNodesAreOccupied() &&
             TestPeer::muByTree(sampler.chain(0), t) ==
               std::vector<double>(chain.tree(t).nodes.size(), 0.0);
    for (double v : forestTotals(sampler, 0)) held = held && v == 0.0;
    return held && TestPeer::treesRouteTheirRows(chain);
  };
  auto runsOn = [&](ConstantLeafSampler& sampler) {
    sampler.sampleNodeParametersFromPrior();
    sampler.run(2, 0, empty);
    bool finite = true;
    for (double v : forestTotals(sampler, 0)) finite = finite && std::isfinite(v);
    return finite;
  };
  {
    SamplerOptions options;
    options.numTrees = 10;
    options.useDart = true;
    std::unique_ptr<ConstantLeafSampler> sampler = make(options, x, 2);
    sampler->run(5, 0, empty);
    PriorHyperparameterDraw draw = sampler->sampleHyperparametersFromPrior(1000);
    const std::vector<double>& weights =
      TestPeer::dart(sampler->chain(0)).probabilities;
    check(draw.forestsDrawn && draw.forestAttempts >= 1 &&
            draw.splitProbabilities == weights && heldAsPrior(*sampler) &&
            runsOn(*sampler),
          "prior hyperparameters: a DART joint draw accepted leaves the "
          "chain at a prior draw of its trees");
  }
  {
    // at 60 rows, 8 columns and 200 trees about one joint draw in a hundred
    // is held, so a budget of one runs out within a few calls
    std::vector<double> xWide(n * 8);
    for (double& v : xWide) v = runif01();
    SamplerOptions options;
    options.numTrees = 200;
    options.useDart = true;
    options.updateK = true;
    options.kHyperprior.degreesOfFreedom = 1.5;
    options.kHyperprior.scale = 2.0;
    std::unique_ptr<ConstantLeafSampler> sampler = make(options, xWide, 8);
    sampler->run(5, 0, empty);
    double k = 0.0;
    bool exhausted = false;
    std::size_t attempts = 0;
    for (int call = 0; call < 20 && !exhausted; ++call) {
      k = TestPeer::forestK(sampler->chain(0));
      PriorHyperparameterDraw draw = sampler->sampleHyperparametersFromPrior(1);
      exhausted = !draw.forestsDrawn;
      attempts = draw.forestAttempts;
    }
    bool bareRoots = true;
    for (size_t t = 0; t < sampler->chain(0).numTrees(); ++t)
      bareRoots = bareRoots && sampler->chain(0).tree(t).nodes.size() == 1;
    check(exhausted && attempts == 1 && bareRoots &&
            TestPeer::forestK(sampler->chain(0)) == k &&
            heldAsPrior(*sampler) && runsOn(*sampler),
          "prior hyperparameters: a DART joint draw exhausted leaves bare "
          "roots and k as it was, a state the sampler holds");

    // three draws, each repeated in calls of one budget until held, from one
    // generator state: the same draws, trees and generator at every budget
    struct Drawn {
      std::vector<double> values;
      std::vector<std::uint64_t> trees;
      std::size_t calls = 0;
    };
    auto drawInCallsOf = [&](std::size_t budget, ext_rng* stream) {
      std::unique_ptr<ConstantLeafSampler> divided =
        makeOn(stream, options, xWide, 8);
      Drawn drawn;
      for (int i = 0; i < 3; ++i) {
        PriorHyperparameterDraw draw;
        do {
          draw = divided->sampleHyperparametersFromPrior(budget);
          ++drawn.calls;
        } while (!draw.forestsDrawn);
        drawn.values.push_back(draw.k[0]);
        drawn.values.insert(drawn.values.end(),
                            draw.splitProbabilities.begin(),
                            draw.splitProbabilities.end());
        for (size_t t = 0; t < divided->chain(0).numTrees(); ++t)
          drawn.trees.push_back(
            treeStructureSignature(divided->chain(0).tree(t)));
      }
      return drawn;
    };
    ext_rng* whole = cloneRng(rng);
    Drawn reference = drawInCallsOf(std::size_t(1) << 20, whole);
    check(reference.calls == 3,
          "prior hyperparameters: a large budget holds each draw in one call");
    for (std::size_t budget : {std::size_t(1), std::size_t(7)}) {
      ext_rng* stream = cloneRng(rng);
      ext_rng* expected = cloneRng(whole);
      Drawn divided = drawInCallsOf(budget, stream);
      check(divided.calls > 3 && divided.values == reference.values &&
              divided.trees == reference.trees &&
              rngStreamsAgree(expected, stream),
            "prior hyperparameters: how DART's joint draws are divided into "
            "calls moves neither the draws nor the generator");
      ext_rng_destroy(expected);
      ext_rng_destroy(stream);
    }
    ext_rng_destroy(whole);
  }

  ext_rng_destroy(rng);
  rngState = savedRngState;
  printf("ok: prior hyperparameter entry\n");
}

static void testDartSparsityRecovery(ext_rng* rng) {
  const size_t n = 250, p = 25;
  std::vector<double> x(n * p), y(n);
  for (double& v : x) v = runif01();
  for (size_t i = 0; i < n; ++i) {
    double u1 = runif01(), u2 = runif01();
    double normal = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    y[i] = 3.0 * x[i] + 3.0 * x[i + n] + 0.5 * normal;  // vars 0 and 1 only
  }

  auto signalMass = [&](bool useDart) {
    SamplerOptions options;
    options.numTrees = 50;
    options.useDart = useDart;
    options.dart.updateDelay = 100;  // half of burn-in, BART-package style
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
                           1.0, 3.0, 0.37804942330213542, options, &rng);
    const size_t numSamples = 300;
    std::vector<uint32_t> varcount(p * numSamples);
    std::vector<double> splitProbs(p * numSamples, -1.0);
    Results results;
    results.variableCounts = varcount.data();
    results.splitProbabilities = splitProbs.data();
    sampler.run(200, numSamples, results);

    if (useDart) {
      // every recorded sample is a simplex over the predictors
      bool inRange = true, sumsToOne = true;
      for (size_t s = 0; s < numSamples; ++s) {
        double sum = 0.0;
        for (size_t j = 0; j < p; ++j) {
          double prob = splitProbs[j + s * p];
          inRange &= prob >= 0.0 && prob <= 1.0;
          sum += prob;
        }
        sumsToOne &= std::fabs(sum - 1.0) < 1.0e-10;
      }
      check(inRange, "dart varprobs in [0, 1]");
      check(sumsToOne, "dart varprobs sum to one");
    } else {
      // recording is dart-only; without it the buffer is left untouched
      bool untouched = true;
      for (double prob : splitProbs) untouched &= prob == -1.0;
      check(untouched, "varprobs untouched without dart");
    }

    double signal = 0.0, total = 0.0;
    for (size_t s = 0; s < numSamples; ++s)
      for (size_t j = 0; j < p; ++j) {
        total += varcount[j + s * p];
        if (j < 2) signal += varcount[j + s * p];
      }
    return signal / total;
  };

  double uniformMass = signalMass(false);
  double dartMass = signalMass(true);
  check(dartMass > uniformMass + 0.15,
        "dart concentrates splits on signal variables");

  printf("ok: dart sparsity recovery (signal mass %.2f uniform -> %.2f dart)\n",
         uniformMass, dartMass);
}

static void testSetPredictorTransaction(ext_rng* rng) {
  const size_t n = 200;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::unique_ptr<ConstantLeafSampler> samplerPtr = makeBurnedInSampler(x, y, n, rng);
  ConstantLeafSampler& sampler(*samplerPtr);

  std::vector<xint_t> codesBefore(storageDigest(sampler.data()));
  std::vector<double> treeFitsBefore(TestPeer::treeFits(sampler.chain(0)));

  // identity swap: new buffer, same values; must accept and preserve fits
  std::vector<double> xCopy(x);
  check(sampler.setPredictor(xCopy.data(), false, false) ==
          PredictorUpdateResult::accepted,
        "identity setPredictor accepted");
  check(storageDigest(sampler.data()) == codesBefore,
        "identity swap preserves codes");
  check(TestPeer::treeFits(sampler.chain(0)) == treeFitsBefore,
        "identity swap preserves fits");

  // constant predictors empty one side of every split: must reject and
  // roll back completely
  std::vector<double> xConstant(n * 2, 0.5);
  check(sampler.setPredictor(xConstant.data(), false, false) ==
          PredictorUpdateResult::rolledBack,
        "degenerate setPredictor rejected");
  check(storageDigest(sampler.data()) == codesBefore,
        "rollback restores codes");
  check(TestPeer::treeFits(sampler.chain(0)) == treeFitsBefore,
        "rollback leaves fits untouched");
  for (size_t t = 0; t < 25; ++t)
    if (!sampler.chain(0).tree(t).bottomNodesAreOccupied()) {
      check(false, "rollback leaves a partition empty");
      break;
    }

  // rejected with updateCutPoints, under either placement: the refreshed
  // grids are one point each, and the cuts, their counts and every split
  // position must be restored too
  std::vector<std::vector<double>> cutsBefore(sampler.data().cutPoints);
  std::vector<std::uint32_t> countsBefore(sampler.data().numCuts);
  SamplerStateData stateBefore, stateAfter;
  sampler.getState(stateBefore);
  for (SplitPlacement placement :
       { SplitPlacement::byPosition, SplitPlacement::byValue }) {
    check(sampler.setPredictor(xConstant.data(), false, true, placement) ==
            PredictorUpdateResult::rolledBack,
          "degenerate setPredictor with new cuts rejected");
    check(sampler.data().cutPoints == cutsBefore &&
            sampler.data().numCuts == countsBefore,
          "rollback restores cuts and their counts");
    sampler.getState(stateAfter);
    check(storageDigest(sampler.data()) == codesBefore &&
            TestPeer::treeFits(sampler.chain(0)) == treeFitsBefore &&
            sameFlatTrees(stateBefore.chains[0].forests[0].trees,
                          stateAfter.chains[0].forests[0].trees),
          "rollback restores codes, fits and every split");
  }

  // the sampler remains usable
  std::vector<double> sigmaDraws(10);
  Results results;
  results.sigma = sigmaDraws.data();
  sampler.run(0, 10, results);
  bool sigmaFinite = true;
  for (double s : sigmaDraws) sigmaFinite &= std::isfinite(s) && s > 0.0;
  check(sigmaFinite, "sampler runs after rollback");

  printf("ok: setPredictor transaction\n");
}

static void testSetPredictorForced(ext_rng* rng) {
  const size_t n = 200;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::unique_ptr<ConstantLeafSampler> samplerPtr = makeBurnedInSampler(x, y, n, rng);
  ConstantLeafSampler& sampler(*samplerPtr);

  // force-install degenerate predictors: every split empties a side, so all
  // trees collapse to their roots with merged parameters
  std::vector<double> xConstant(n * 2, 0.5);
  check(sampler.setPredictor(xConstant.data(), true, true) ==
          PredictorUpdateResult::accepted,
        "forced setPredictor accepted");

  bool allCollapsed = true, occupied = true;
  for (size_t t = 0; t < 25; ++t) {
    allCollapsed &= sampler.chain(0).tree(t).hasSingleNode();
    occupied &= sampler.chain(0).tree(t).bottomNodesAreOccupied();
  }
  check(allCollapsed, "forced degenerate update collapses trees");
  check(occupied, "collapsed trees keep observations");

  // fits stay consistent: totalFits == sum of constant tree fits
  double fitSum = 0.0;
  for (size_t t = 0; t < 25; ++t)
    fitSum += TestPeer::treeFits(sampler.chain(0))[t * n];
  checkNear(forestTotals(sampler, 0)[0], fitSum, 1e-10,
            "forced update keeps fit identity");

  std::vector<double> sigmaDraws(10);
  Results results;
  results.sigma = sigmaDraws.data();
  sampler.run(0, 10, results);
  bool sigmaFinite = true;
  for (double s : sigmaDraws) sigmaFinite &= std::isfinite(s) && s > 0.0;
  check(sigmaFinite, "sampler runs after forced update");

  printf("ok: forced setPredictor\n");
}

// A forced re-cut over a constant column leaves the one point a creation
// gives it, every split on the column merged, and the own-state round-trips.
static void testDegenerateReCutRoundTrips(ext_rng* rng) {
  const size_t n = 200;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::unique_ptr<ConstantLeafSampler> samplerPtr = makeBurnedInSampler(x, y, n, rng);
  ConstantLeafSampler& sampler(*samplerPtr);

  std::vector<double> xDegenerate(x);
  for (size_t i = 0; i < n; ++i) xDegenerate[i] = 0.5;  // column 0 constant
  check(sampler.setPredictor(xDegenerate.data(), true, true) ==
          PredictorUpdateResult::accepted,
        "forced re-cut over a constant column accepted");
  check(sampler.data().cutPoints[0] == std::vector<double>{0.5} &&
          sampler.data().numCuts[0] == 1,
        "degenerate re-cut leaves one point at the value");
  bool merged = true;
  for (size_t t = 0; t < 25; ++t) {
    const Tree& tree = sampler.chain(0).tree(t);
    std::vector<int32_t> subtree;
    tree.fillSubtree(0, subtree);
    for (int32_t i : subtree)
      merged &= tree.at(i).isBottom() || tree.at(i).rule.variableIndex != 0;
    merged &= tree.bottomNodesAreOccupied();
  }
  check(merged, "no split is left on the constant column");

  SamplerStateData st, st2;
  sampler.getState(st);
  // a same-spec restore skips re-quantization, so no raw is consulted
  check(restoresExactly(sampler, st),
        "state over a degenerate column restores as stored");
  sampler.getState(st2);
  check(statesAgree(st, st2), "degenerate-column state round trip agrees");
  printf("ok: degenerate re-cut round trip\n");
}

static int countCatMissingRight(const Tree& t, int32_t i, size_t col) {
  const Node& nd(t.at(i));
  if (nd.isBottom()) return 0;
  int here = (static_cast<size_t>(nd.rule.variableIndex) == col &&
              nd.rule.missingGoesRight()) ? 1 : 0;
  return here + countCatMissingRight(t, nd.leftChild, col) +
         countCatMissingRight(t, nd.leftChild + 1, col);
}

// A category-changing mutation that fills a factor column leaves its live
// rules routing a missing value right. The column stays able to hold one, so
// the rules keep their directions, getState emits masks inside the reachable
// gauge and the sampler's own state round-trips.
static void testCategoricalMissingRoundTrips(ext_rng* rng) {
  const size_t n = 300, p = 2;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    bool missing = runif01() < 0.25;
    x[i] = missing ? std::nan("")
                   : static_cast<double>(static_cast<int>(runif01() * 3.0) % 3);
    x[i + n] = runif01();
    double cat = missing ? 1.5 : x[i];
    y[i] = 3.0 * (cat - 1.0) + 2.0 * (x[i + n] - 0.5) + 0.2 * (runif01() - 0.5);
  }
  x[0] = 0.0; x[1] = 1.0; x[2] = 2.0;  // every category present

  std::vector<ColumnKind> types = {ColumnKind::categorical,
                                   ColumnKind::numeric};
  SamplerOptions options;
  options.numTrees = 50;
  options.predictors.columnTypes = types.data();
  ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                         ResponseFamily::gaussian, 1.0, 3.0,
                         0.37804942330213542, options, &rng);
  Results empty;
  sampler.run(200, 0, empty);

  int missingRight = 0;
  for (size_t t = 0; t < options.numTrees; ++t)
    missingRight += countCatMissingRight(sampler.chain(0).tree(t), 0, 0);
  check(missingRight > 0, "burn-in routes a categorical missing value right");

  // fill every missing value: the flag stays up and the rules keep routing
  // the category the column holds no more
  std::vector<double> noMissing(x.begin(), x.begin() + n);
  for (double& v : noMissing) if (std::isnan(v)) v = 1.0;
  size_t col0 = 0;
  check(sampler.updatePredictor(noMissing.data(), &col0, 1, true, false) ==
          PredictorUpdateResult::accepted,
        "forced drop of the categorical missing values accepted");
  int stillRight = 0;
  for (size_t t = 0; t < options.numTrees; ++t)
    stillRight += countCatMissingRight(sampler.chain(0).tree(t), 0, 0);
  check(sampler.data().hasMissing[0] != 0 && stillRight > 0,
        "the filled column keeps its flag and its rules their directions");

  SamplerStateData st, st2;
  sampler.getState(st);
  check(sampler.setState(st, nullptr),
        "categorical state restores after missing drop");
  sampler.getState(st2);
  check(statesAgree(st, st2), "categorical missing-drop round trip agrees");
  printf("ok: categorical missing round trip\n");
}

static void testUpdatePredictorColumns(ext_rng* rng) {
  const size_t n = 200;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::unique_ptr<ConstantLeafSampler> samplerPtr = makeBurnedInSampler(x, y, n, rng);
  ConstantLeafSampler& sampler(*samplerPtr);

  std::vector<xint_t> codesBefore(storageDigest(sampler.data()));

  // jittered column: usually accepted; either way the sampler must stay
  // consistent, and rejection must restore the column bitwise
  std::vector<double> column0Before(x.begin(), x.begin() + n);
  std::vector<double> jittered(column0Before);
  for (double& v : jittered) v += 0.001 * (runif01() - 0.5);
  size_t columnIndex = 0;
  bool accepted = sampler.updatePredictor(jittered.data(), &columnIndex, 1,
                                          false, false) ==
                  PredictorUpdateResult::accepted;
  // the store owns codes and no raw, so the invariant is on the codes: the
  // installed values quantized, or the snapshot restored bitwise on rollback
  bool columnMatches = true;
  for (size_t i = 0; i < n; ++i) {
    columnMatches &= sampler.data().codeAt(0, i) ==
      (accepted ? sampler.data().codeFor(0, jittered[i]) : codesBefore[i]);
  }
  check(columnMatches, "updatePredictor installs or restores the column");

  // degenerate single column: rejected, second column untouched
  std::vector<double> constantColumn(n, 0.25);
  check(sampler.updatePredictor(constantColumn.data(), &columnIndex, 1,
                                false, false) ==
          PredictorUpdateResult::rolledBack,
        "degenerate column update rejected");
  bool otherUntouched = true;
  for (size_t i = 0; i < n; ++i)
    otherUntouched &= sampler.data().codeAt(1, i) == codesBefore[i + n];
  check(otherUntouched, "rejected column update leaves other columns");

  printf("ok: updatePredictor columns\n");
}

static void testPerObservationUpdate(ext_rng* rng) {
  const size_t n = 200;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::unique_ptr<ConstantLeafSampler> samplerPtr = makeBurnedInSampler(x, y, n, rng);
  ConstantLeafSampler& sampler(*samplerPtr);

  // identity: every observation trivially remains in its leaf
  std::vector<double> identity(x.begin(), x.begin() + n);
  std::unique_ptr<bool[]> installed(new bool[n]);
  check(sampler.updatePredictorPerObservation(identity.data(), 0,
                                              installed.get()),
        "identity per-observation update finalizes");
  bool allInstalled = true;
  for (size_t i = 0; i < n; ++i) allInstalled &= installed[i];
  check(allInstalled, "identity per-observation update installs all");

  // push everything far right: last occupants of left leaves must roll back
  std::vector<double> extreme(n, 10.0);
  check(sampler.updatePredictorPerObservation(extreme.data(), 0,
                                              installed.get()),
        "aggressive per-observation update finalizes");

  size_t numInstalled = 0;
  bool valuesConsistent = true;
  for (size_t i = 0; i < n; ++i) {
    // the store owns codes, not raw: an installed cell carries the new value's
    // code, a rolled-back one keeps the old value's code (per-cell)
    if (installed[i]) {
      ++numInstalled;
      valuesConsistent &=
        sampler.data().codeAt(0, i) == sampler.data().codeFor(0, 10.0);
    } else {
      valuesConsistent &=
        sampler.data().codeAt(0, i) == sampler.data().codeFor(0, identity[i]);
    }
  }
  check(numInstalled > 0 && numInstalled < n,
        "aggressive update installs some, rolls back last occupants");
  check(valuesConsistent, "per-observation rollback is per-cell");

  bool occupied = true;
  for (size_t t = 0; t < 25; ++t)
    occupied &= sampler.chain(0).tree(t).bottomNodesAreOccupied();
  check(occupied, "per-observation update keeps every leaf occupied");

  printf("ok: per-observation update (%zu/%zu installed)\n", numInstalled, n);
}

static void testJointPerObservationUpdate() {
  ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  if (rngA == NULL || rngB == NULL || ext_rng_setSeed(rngA, 17) != 0 ||
      ext_rng_setSeed(rngB, 31) != 0) {
    check(false, "joint update rng creation");
    return;
  }

  const size_t n = 200;
  std::vector<double> xA, yA, xB, yB;
  makeMutationData(xA, yA, n);
  // second sampler shares column 0 but has its own response and second column
  xB = xA;
  yB.resize(n);
  for (size_t i = 0; i < n; ++i) {
    xB[i + n] = runif01();
    yB[i] = -3.0 * (xB[i] - 0.5) + xB[i + n] + 0.2 * (runif01() - 0.5);
  }

  SamplerOptions options;
  options.numTrees = 25;
  Sampler<ConstantGaussianLeaf> samplerA(
    xA.data(), yA.data(), n, size_t(2), nullptr, nullptr, ResponseFamily::gaussian, 1.0, 3.0,
    0.37804942330213542, options, &rngA);
  Sampler<ConstantGaussianLeaf> samplerB(
    xB.data(), yB.data(), n, size_t(2), nullptr, nullptr, ResponseFamily::gaussian, 1.0, 3.0,
    0.37804942330213542, options, &rngB);
  Results empty;
  samplerA.run(100, 0, empty);
  samplerB.run(100, 0, empty);

  std::vector<double> extreme(n, 10.0);
  std::unique_ptr<bool[]> installed(new bool[n]);
  SamplerBase* samplers[] = {&samplerA, &samplerB};
  size_t columns[] = {0, 0};
  check(updatePredictorPerObservationJointly(samplers, 2, extreme.data(),
                                             columns, installed.get()),
        "joint per-observation update finalizes");

  // all-or-none: the shared column stays identical across samplers. Both were
  // built from the same column-0 values, so they share its cut grid and codes
  // agree; the store owns codes, not raw
  bool columnsAgree = true, valuesConsistent = true;
  size_t numInstalled = 0;
  for (size_t i = 0; i < n; ++i) {
    columnsAgree &=
      samplerA.data().codeAt(0, i) == samplerB.data().codeAt(0, i);
    if (installed[i]) {
      ++numInstalled;
      valuesConsistent &=
        samplerA.data().codeAt(0, i) ==
        samplerA.data().codeFor(0, 10.0);
    } else {
      valuesConsistent &=
        samplerA.data().codeAt(0, i) ==
        samplerA.data().codeFor(0, xB[i]);
    }
  }
  check(columnsAgree, "joint update keeps shared column identical");
  check(valuesConsistent, "joint update installs all-or-none per observation");
  check(numInstalled > 0 && numInstalled < n,
        "joint aggressive update is partial");

  bool occupied = true;
  for (size_t t = 0; t < 25; ++t)
    occupied &= samplerA.chain(0).tree(t).bottomNodesAreOccupied() &&
                samplerB.chain(0).tree(t).bottomNodesAreOccupied();
  check(occupied, "joint update keeps every leaf occupied in both samplers");

  ext_rng_destroy(rngB);
  ext_rng_destroy(rngA);

  printf("ok: joint per-observation update (%zu/%zu installed)\n",
         numInstalled, n);
}

// A joint update whose values a sampler's leaf cannot standardize is refused
// before anything moves, naming that sampler and its own column: sampler 0
// takes no leaf covariate and holds the shared column second, sampler 1's
// linear leaf takes it and holds it first, and row r is infinite. Neither
// store changes and sampler 0's generator, which draws the scan order, does
// not move. The data are built without the shared runif01 stream.
static void testJointLeafCovariateRefusal() {
  const size_t n = 60, r = 37;
  std::vector<double> shared(n), x0(2 * n), x1(2 * n), y(n);
  for (size_t i = 0; i < n; ++i) {
    shared[i] = static_cast<double>((i * 37) % n) / static_cast<double>(n);
    double other = std::sin(static_cast<double>(i));
    x0[i] = other;
    x0[i + n] = shared[i];
    x1[i] = shared[i];
    x1[i + n] = other;
    y[i] = shared[i] + 0.5 * other;
  }

  ext_rng* rng0 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rng1 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng0, 4101u);
  ext_rng_setSeed(rng1, 4102u);
  SamplerOptions options;
  options.numTrees = 5;
  Sampler<ConstantGaussianLeaf> sampler0(
    x0.data(), y.data(), n, size_t(2), nullptr, nullptr,
    ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options, &rng0);
  size_t covariates[] = {0};
  options.leafCovariateColumns = covariates;
  options.numLeafCovariates = 1;
  Sampler<LinearGaussianLeaf> sampler1(
    x1.data(), y.data(), n, size_t(2), nullptr, nullptr,
    ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options, &rng1);
  Results empty;
  sampler0.run(10, 0, empty);
  sampler1.run(10, 0, empty);

  std::vector<xint_t> codes0 = storageDigest(sampler0.data());
  std::vector<xint_t> codes1 = storageDigest(sampler1.data());
  size_t stateLength = ext_rng_getSerializedStateLength(rng0);
  std::vector<unsigned char> generatorBefore(stateLength),
    generatorAfter(stateLength);
  ext_rng_writeSerializedState(rng0, generatorBefore.data());

  std::vector<double> newColumn(shared);
  newColumn[r] = INFINITY;
  std::unique_ptr<bool[]> installed(new bool[n]);
  SamplerBase* samplers[] = {&sampler0, &sampler1};
  const size_t columns[] = {1, 0};
  bool refused = false;
  try {
    (void) updatePredictorPerObservationJointly(samplers, 2, newColumn.data(),
                                                columns, installed.get());
  } catch (const JointLeafStandardizationError& error) {
    refused = error.sampler == 1 &&
              error.reason == LeafStandardizationError::Reason::infinite &&
              error.row == r && error.column == columns[1];
  }
  check(refused, "joint update: an infinite leaf covariate value is refused, "
                 "naming the refusing sampler, its column and the row");

  ext_rng_writeSerializedState(rng0, generatorAfter.data());
  check(storageDigest(sampler0.data()) == codes0 &&
          storageDigest(sampler1.data()) == codes1,
        "joint update: a refused call leaves both stores as they were");
  check(generatorAfter == generatorBefore,
        "joint update: a refused call draws no scan order");

  ext_rng_destroy(rng1);
  ext_rng_destroy(rng0);
  printf("ok: joint per-observation update refuses a leaf covariate value\n");
}

// Committing an NA into a previously NA-free ordinal column through a
// per-observation session must mark the column missing (setCell owns the flag)
// and leave its rules the directions the session judged the row under, so the
// closing rebuild and a fresh descent route the naCode alike. A local generator
// and a restored rngState leave the shared stream untouched for the downstream
// snapshots.
static void testPerObservationMissingCommit(ext_rng* /*rng*/) {
  std::uint64_t savedRngState = rngState;
  const size_t n = 200;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(localRng, 13579u);
  std::unique_ptr<ConstantLeafSampler> samplerPtr =
    makeBurnedInSampler(x, y, n, localRng);
  ConstantLeafSampler& sampler(*samplerPtr);
  check(!sampler.data().hasMissing[0], "column 0 starts NA-free");

  // drive column 0 fully missing; the guard installs the NAs that keep every
  // leaf occupied and rolls the rest back per cell
  std::vector<double> missing(n, std::nan(""));
  std::unique_ptr<bool[]> installed(new bool[n]);
  check(sampler.updatePredictorPerObservation(missing.data(), 0,
                                              installed.get()),
        "all-missing per-observation update finalizes");

  size_t numInstalled = 0;
  for (size_t i = 0; i < n; ++i) numInstalled += installed[i] ? 1 : 0;
  check(numInstalled > 0, "some NA cells install");
  check(sampler.data().hasMissing[0],
        "committing an NA marks the ordinal column missing");

  // a fresh descent must land every observation where the closing rebuild
  // counted it: a per-leaf descent tally equal to each reached node's stored
  // occupancy (dead arena slots are never descended into)
  bool consistent = true;
  const size_t numTrees = 25;
  for (size_t t = 0; t < numTrees && consistent; ++t) {
    const Tree& tree(sampler.chain(0).tree(t));
    std::vector<size_t> descentCount(tree.nodes.size(), 0);
    for (size_t i = 0; i < n; ++i)
      ++descentCount[static_cast<size_t>(
        tree.findBottomNodeForObservation(sampler.data(), i))];
    for (size_t i = 0; i < n; ++i) {
      int32_t leaf = tree.findBottomNodeForObservation(sampler.data(), i);
      consistent &= descentCount[static_cast<size_t>(leaf)] ==
        tree.at(leaf).numObservations;
    }
  }
  check(consistent, "descent tally matches the finalize partition after NA commit");

  ext_rng_destroy(localRng);
  rngState = savedRngState;
  printf("ok: per-observation missing commit (%zu/%zu installed)\n",
         numInstalled, n);
}

static void testQuantilePredictorUpdate(ext_rng* rng) {
  const size_t n = 200;
  // discrete predictors so quantile cut counts are small and controllable
  std::vector<double> x(n * 2), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % 10);
    x[i + n] = runif01();
    y[i] = 0.5 * x[i] + 2.0 * x[i + n] + 0.2 * (runif01() - 0.5);
  }

  SamplerOptions options;
  options.numTrees = 25;
  options.useQuantiles = true;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr, ResponseFamily::gaussian,
                         1.0, 3.0, 0.37804942330213542, options, &rng);
  Results empty;
  sampler.run(100, 0, empty);

  check(sampler.data().numCuts[0] == 9, "sampler builds quantile cuts");

  // a coarser column with updateCutPoints is never refused for its count:
  // unforced it is accepted with the three points its values induce, or
  // rolled back with nothing changed
  std::vector<xint_t> codesBefore(storageDigest(sampler.data()));
  std::vector<double> cutsBefore(sampler.data().cutPoints[0]);
  SamplerStateData stateBefore, stateAfter;
  sampler.getState(stateBefore);
  std::vector<double> coarse(n);
  for (size_t i = 0; i < n; ++i) coarse[i] = static_cast<double>(i % 4);
  size_t columnIndex = 0;
  PredictorUpdateResult refreshed =
    sampler.updatePredictor(coarse.data(), &columnIndex, 1, false, true);
  sampler.getState(stateAfter);
  bool rolledBack = refreshed == PredictorUpdateResult::rolledBack &&
    storageDigest(sampler.data()) == codesBefore &&
    sampler.data().cutPoints[0] == cutsBefore &&
    sampler.data().numCuts[0] == 9 && statesAgree(stateBefore, stateAfter);
  bool accepted = refreshed == PredictorUpdateResult::accepted &&
    sampler.data().cutPoints[0] == std::vector<double>{0.5, 1.5, 2.5} &&
    sampler.data().numCuts[0] == 3;
  check(rolledBack || accepted,
        "coarser quantile column update shrinks the grid or changes nothing");
  if (accepted) {
    check(sampler.updatePredictor(x.data(), &columnIndex, 1, true, true) ==
            PredictorUpdateResult::accepted &&
            sampler.data().cutPoints[0] == cutsBefore,
          "the first values forced back derive the first grid");
    sampler.getState(stateBefore);
    codesBefore = storageDigest(sampler.data());
  }
  // forced, the grid is the three points and the state restores as stored
  {
    std::unique_ptr<ConstantLeafSampler> twin =
      std::make_unique<ConstantLeafSampler>(
        x.data(), y.data(), n, size_t(2), nullptr, nullptr,
        ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options, &rng);
    twin->run(40, 0, empty);
    check(twin->updatePredictor(coarse.data(), &columnIndex, 1, true, true) ==
            PredictorUpdateResult::accepted &&
            twin->data().cutPoints[0] == std::vector<double>{0.5, 1.5, 2.5},
          "a forced coarser quantile update leaves the three induced points");
    SamplerStateData forced;
    twin->getState(forced);
    bool onGrid = true;
    for (size_t t = 0; t < 25; ++t) {
      const Tree& tree = twin->chain(0).tree(t);
      std::vector<int32_t> subtree;
      tree.fillSubtree(0, subtree);
      for (int32_t i : subtree)
        onGrid &= tree.at(i).isBottom() || tree.at(i).rule.variableIndex != 0 ||
                  (tree.at(i).rule.splitIndex() < 3 &&
                   !tree.splitIsOutsideInterval(twin->data(), i));
      onGrid &= tree.bottomNodesAreOccupied();
    }
    check(onGrid && restoresExactly(*twin, forced),
          "every split is on the shorter grid and the state restores as stored");
  }

  // same column without cut refresh follows normal transaction semantics
  PredictorUpdateResult result =
    sampler.updatePredictor(coarse.data(), &columnIndex, 1, false, false);
  check(result == PredictorUpdateResult::accepted ||
          result == PredictorUpdateResult::rolledBack,
        "coarser column without cut refresh is transactional");

  std::vector<double> sigmaDraws(5);
  Results results;
  results.sigma = sigmaDraws.data();
  sampler.run(0, 5, results);
  bool sigmaFinite = true;
  for (double s : sigmaDraws) sigmaFinite &= std::isfinite(s) && s > 0.0;
  check(sigmaFinite, "sampler runs after quantile updates");

  printf("ok: quantile predictor updates\n");
}

namespace {

// every split on column j in every live tree of chain 0, mean then variance,
// as (tree, node, position); a variance tree's index follows the mean trees'
struct SplitAt {
  size_t tree;
  int32_t node, position;
  bool operator==(const SplitAt& o) const {
    return tree == o.tree && node == o.node && position == o.position;
  }
};
template <typename S>
std::vector<SplitAt> splitsOnColumn(S& sampler, size_t j) {
  std::vector<SplitAt> out;
  auto& chain = sampler.chain(0);
  size_t id = 0;
  auto collect = [&](const Tree& tree) {
    std::vector<int32_t> subtree;
    tree.fillSubtree(0, subtree);
    for (int32_t i : subtree)
      if (!tree.at(i).isBottom() &&
          static_cast<size_t>(tree.at(i).rule.variableIndex) == j)
        out.push_back({id, i, tree.at(i).rule.splitIndex()});
    ++id;
  };
  for (size_t f = 0; f < chain.numForests(); ++f)
    for (size_t t = 0; t < chain.numTreesInForest(f); ++t)
      collect(chain.treeInForest(f, t));
  if (chain.hasVarianceForest())
    for (size_t t = 0; t < chain.numVarianceTrees(); ++t)
      collect(chain.varianceTree(t));
  return out;
}
template <typename S>
const Tree& liveTree(S& sampler, size_t id) {
  auto& chain = sampler.chain(0);
  size_t numMean = chain.numTreesInForest(0);
  return id < numMean ? chain.treeInForest(0, id)
                      : chain.varianceTree(id - numMean);
}
/// Whether the splits on column \p j at or below \p node, rescaled from
/// \p oldCount points to \p newCount in the interval [\p min, \p max) their
/// ancestors leave, include one whose interval is empty.
bool rescalingEmptiesAnInterval(const Tree& tree, int32_t node, size_t j,
                                size_t oldCount, size_t newCount, int32_t min,
                                int32_t max) {
  if (tree.at(node).isBottom()) return false;
  const int32_t left = tree.at(node).leftChild;
  int32_t leftMax = max, rightMin = min;
  if (static_cast<size_t>(tree.at(node).rule.variableIndex) == j) {
    if (min >= max) return true;
    const int32_t position = std::min(
      std::max(Tree::rescaledSplitIndex(tree.at(node).rule.splitIndex(),
                                        oldCount, newCount),
               min),
      max - 1);
    leftMax = position;
    rightMin = position + 1;
  }
  return rescalingEmptiesAnInterval(tree, left, j, oldCount, newCount, min,
                                    leftMax) ||
         rescalingEmptiesAnInterval(tree, left + 1, j, oldCount, newCount,
                                    rightMin, max);
}
// whether every tree is occupied with no split on column j past the grid or
// outside its interval
template <typename S>
bool splitsStand(S& sampler, size_t j) {
  auto& chain = sampler.chain(0);
  size_t numTrees = chain.numTreesInForest(0) +
    (chain.hasVarianceForest() ? chain.numVarianceTrees() : 0);
  for (size_t id = 0; id < numTrees; ++id)
    if (!liveTree(sampler, id).bottomNodesAreOccupied()) return false;
  for (const SplitAt& split : splitsOnColumn(sampler, j))
    if (split.position >= static_cast<int32_t>(sampler.data().numCuts[j]) ||
        liveTree(sampler, split.tree)
          .splitIsOutsideInterval(sampler.data(), split.node))
      return false;
  return true;
}

// a heteroscedastic sampler with strong signal in column 0, burned in
struct RefreshFixture {
  static constexpr size_t n = 200;
  std::vector<double> x, y;
  ext_rng* rng;
  std::unique_ptr<ConstantLeafSampler> sampler;
  explicit RefreshFixture(bool placeholder = false) : x(n * 2), y(n) {
    std::uint64_t saved = rngState;
    rngState = 5150u;
    for (double& v : x) v = runif01();
    for (size_t i = 0; i < n; ++i)
      y[i] = 4.0 * (x[i] > 0.5 ? 1.0 : 0.0) + 2.0 * x[i] +
        (x[i] > 0.3 ? 1.0 : 0.3) * (runif01() - 0.5);
    if (placeholder)
      for (size_t i = 0; i < n; ++i) x[i + n] = 0.0;
    rngState = saved;
    rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng_setSeed(rng, 8086u);
    SamplerOptions options;
    options.numTrees = 12;
    options.numVarianceTrees = 4;
    sampler = std::make_unique<ConstantLeafSampler>(
      x.data(), y.data(), n, size_t(2), nullptr, nullptr,
      ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options, &rng);
    Results empty;
    sampler->run(60, 0, empty);
  }
  ~RefreshFixture() { ext_rng_destroy(rng); }
  /// Runs a sweep at a time until \p isReached returns true, 500 at the most;
  /// whether it did.
  template <typename Predicate>
  bool runUntil(Predicate isReached) {
    Results empty;
    for (int sweep = 0; sweep < 500; ++sweep) {
      if (isReached()) return true;
      sampler->run(1, 0, empty);
    }
    return isReached();
  }
  size_t numSplits() {
    return splitsOnColumn(*sampler, 0).size() +
           splitsOnColumn(*sampler, 1).size();
  }
  // what a rolled-back transaction must leave as it was
  struct Image {
    std::vector<xint_t> codes;
    std::vector<std::vector<double>> cuts;
    std::vector<std::uint32_t> counts;
    std::vector<SplitAt> splits;
    SamplerStateData state;
  };
  Image image() {
    Image out;
    out.codes = storageDigest(sampler->data());
    out.cuts = sampler->data().cutPoints;
    out.counts = sampler->data().numCuts;
    out.splits = splitsOnColumn(*sampler, 0);
    sampler->getState(out.state);
    return out;
  }
  bool unchangedFrom(const Image& before) {
    Image now = image();
    return now.codes == before.codes && now.cuts == before.cuts &&
           now.counts == before.counts && now.splits == before.splits &&
           statesAgree(before.state, now.state);
  }
  bool hasMeanAndVarianceSplits() {
    bool mean = false, variance = false;
    for (const SplitAt& split : splitsOnColumn(*sampler, 0))
      (split.tree < 12 ? mean : variance) = true;
    return mean && variance;
  }
};

}  // namespace

// A refresh under the position rule. With the count unchanged no position
// moves; with it changed each is rescaled, forced (what cannot stand merged)
// and unforced (accepted with every position the rescaled one, or rolled
// back with points, counts, codes and trees as before); a column of one
// point grows to the asked count.
static void testRefreshCountChange() {
  const size_t n = RefreshFixture::n;
  size_t column = 0;
  double ulp = std::numeric_limits<double>::epsilon();
  std::vector<double> narrow(n), scaled(n);

  {  // an unchanged count: the affine image keeps every code and position
    RefreshFixture f;
    check(f.hasMeanAndVarianceSplits(),
          "refresh by position: mean and variance trees split on the column");
    for (size_t i = 0; i < n; ++i) scaled[i] = 2.0 * f.x[i] + 1.0;
    RefreshFixture::Image before = f.image();
    check(f.sampler->updatePredictor(scaled.data(), &column, 1, false, true) ==
            PredictorUpdateResult::accepted &&
            f.sampler->data().numCuts[0] == before.counts[0] &&
            f.sampler->data().cutPoints[0] != before.cuts[0] &&
            splitsOnColumn(*f.sampler, 0) == before.splits,
          "refresh by position: an unchanged count keeps every position");
  }
  {  // a shrink to four points, unforced: a split whose ancestors' splits
     // leave it none of the four cannot stand, so the transaction rolls back
     // whole
    RefreshFixture f;
    const std::size_t numCuts = f.sampler->data().numCuts[0];
    check(f.runUntil([&] {
            for (size_t id = 0; id < 16; ++id)
              if (rescalingEmptiesAnInterval(liveTree(*f.sampler, id), 0, 0,
                                             numCuts, 4, 0, 4))
                return true;
            return false;
          }),
          "refresh by position: four points leave some split none");
    for (size_t i = 0; i < n; ++i)
      narrow[i] = 1.0 + ulp * static_cast<double>(i % 5);
    RefreshFixture::Image before = f.image();
    check(f.sampler->updatePredictor(narrow.data(), &column, 1, false, true) ==
            PredictorUpdateResult::rolledBack,
          "refresh by position: an unforced shrink the trees cannot hold "
          "rolls back");
    check(f.unchangedFrom(before),
          "refresh by position: the rollback restores points, counts, codes "
          "and every split");
    // forced: four points, one per gap of the five values, every split on
    // them inside its interval
    check(f.sampler->updatePredictor(narrow.data(), &column, 1, true, true) ==
            PredictorUpdateResult::accepted &&
            f.sampler->data().numCuts[0] == 4 &&
            f.sampler->data().cutPoints[0].size() == 4,
          "refresh by position: a forced shrink leaves the four points");
    check(splitsStand(*f.sampler, 0),
          "refresh by position: no split past the shorter grid or outside "
          "its interval, no empty leaf");
    SamplerStateData forced;
    f.sampler->getState(forced);
    check(restoresExactly(*f.sampler, forced),
          "refresh by position: the shrunken sampler restores as stored");
    Results empty;
    f.sampler->run(10, 0, empty);
    f.sampler->getState(forced);
    bool finite = true;
    for (const std::vector<FlatNode>& tree : forced.chains[0].forests[0].trees)
      for (const FlatNode& node : tree) finite &= std::isfinite(node.value);
    check(finite && restoresExactly(*f.sampler, forced),
          "refresh by position: it runs on and restores itself");
  }
  {  // a count that doubles, unforced: a grid set at 50 points, refreshed to
     // the 100 a creation derives; position i goes to 2 i + 1
    RefreshFixture f;
    std::vector<double> fifty(50);
    for (size_t k = 0; k < 50; ++k)
      fifty[k] = (static_cast<double>(k) + 0.5) / 50.0;
    const double* grids[] = { fifty.data() };
    std::uint32_t count = 50;
    f.sampler->setCutPoints(grids, &count, &column, 1, f.x.data());
    RefreshFixture::Image before = f.image();
    std::vector<double> values(f.x.begin(), f.x.begin() + n);
    PredictorUpdateResult result =
      f.sampler->updatePredictor(values.data(), &column, 1, false, true);
    std::vector<SplitAt> after = splitsOnColumn(*f.sampler, 0);
    bool rescaled = result == PredictorUpdateResult::accepted &&
      f.sampler->data().numCuts[0] == 100 && after.size() == before.splits.size();
    for (size_t k = 0; rescaled && k < after.size(); ++k)
      rescaled = after[k].tree == before.splits[k].tree &&
                 after[k].node == before.splits[k].node &&
                 after[k].position == 2 * before.splits[k].position + 1;
    check(!before.splits.empty() && rescaled,
          "refresh by position: an unforced growth rescales every position");
  }
  {  // from the one point of a placeholder column
    RefreshFixture f(true);
    check(f.sampler->data().numCuts[1] == 1 &&
            splitsOnColumn(*f.sampler, 1).empty(),
          "refresh by position: a placeholder column holds one point, no split");
    std::vector<double> latent(n);
    for (size_t i = 0; i < n; ++i) {
      double step = 0.6180339887498949 * static_cast<double>(i + 1);
      latent[i] = step - std::floor(step);
    }
    column = 1;
    check(f.sampler->updatePredictor(latent.data(), &column, 1, false, true) ==
            PredictorUpdateResult::accepted &&
            f.sampler->data().numCuts[1] == 100,
          "refresh by position: one point grows to the asked count, unforced");
    SamplerStateData grown;
    f.sampler->getState(grown);
    check(restoresExactly(*f.sampler, grown),
          "refresh by position: the grown sampler restores as stored");
  }
  printf("ok: a refresh that changes a column's count rescales positions\n");
}

// A refresh under the value rule: each split moves to the new point nearest
// its old threshold inside its interval, forced and unforced; an unforced
// refresh the trees cannot hold puts them back; a refresh that leaves the
// grid as it was moves nothing.
static void testRefreshByValue() {
  const size_t n = RefreshFixture::n;
  size_t column = 0;
  std::vector<double> shifted(n);

  // every surviving split of `after` sits on the point of its interval
  // nearest the threshold its node held before
  auto nearest = [&](RefreshFixture& f, const RefreshFixture::Image& before,
                     size_t* numMoved) {
    const std::vector<double>& cuts = f.sampler->data().cutPoints[0];
    const std::vector<double>& oldCuts = before.cuts[0];
    std::vector<SplitAt> after = splitsOnColumn(*f.sampler, 0);
    for (const SplitAt& split : after) {
      const SplitAt* old = nullptr;
      for (const SplitAt& b : before.splits)
        if (b.tree == split.tree && b.node == split.node) old = &b;
      if (old == nullptr) return false;
      double threshold = oldCuts[static_cast<size_t>(old->position)];
      int32_t left, right;
      liveTree(*f.sampler, split.tree)
        .splitInterval(f.sampler->data(), split.node, 0, &left, &right);
      if (split.position < left || split.position > right) return false;
      double held = std::fabs(cuts[static_cast<size_t>(split.position)] -
                              threshold);
      for (int32_t i = left; i <= right; ++i)
        if (std::fabs(cuts[static_cast<size_t>(i)] - threshold) < held)
          return false;
      if (split.position != old->position) ++*numMoved;
    }
    return true;
  };

  {  // the grid as it was: nothing moves, forced or not
    RefreshFixture f;
    RefreshFixture::Image before = f.image();
    std::vector<double> values(f.x.begin(), f.x.begin() + n);
    check(f.sampler->updatePredictor(values.data(), &column, 1, false, true,
                                     SplitPlacement::byValue) ==
            PredictorUpdateResult::accepted &&
            f.unchangedFrom(before),
          "refresh by value: the same values leave grid and trees as they were");
  }
  {  // shifted by three and a half points' spacing: by position nothing
     // would move; by value each threshold stays near where it was
    RefreshFixture f, twin;
    double spacing = f.sampler->data().cutPoints[0][1] -
                     f.sampler->data().cutPoints[0][0];
    for (size_t i = 0; i < n; ++i) shifted[i] = f.x[i] + 3.5 * spacing;
    RefreshFixture::Image before = f.image();
    check(twin.sampler->updatePredictor(shifted.data(), &column, 1, true, true) ==
            PredictorUpdateResult::accepted &&
            splitsOnColumn(*twin.sampler, 0) == before.splits,
          "refresh by position: the shifted grid keeps every position");
    check(f.sampler->updatePredictor(shifted.data(), &column, 1, true, true,
                                     SplitPlacement::byValue) ==
            PredictorUpdateResult::accepted &&
            f.sampler->data().cutPoints == twin.sampler->data().cutPoints,
          "refresh by value: forced, the grid is the one position derives");
    size_t numMoved = 0;
    check(nearest(f, before, &numMoved) && numMoved > 0 &&
            splitsStand(*f.sampler, 0),
          "refresh by value: forced, each surviving split is on the point "
          "nearest its old threshold inside its interval");
    SamplerStateData forced;
    f.sampler->getState(forced);
    check(restoresExactly(*f.sampler, forced),
          "refresh by value: the forced sampler restores as stored");
  }
  {  // unforced, shifted by a point and a half's spacing, on the trees of 20
     // sweeps or more: taken, every split moved by value and no tree's shape
     // changed, exactly where forcing it on the same trees merges nothing,
     // and otherwise put back
    RefreshFixture f;
    double spacing = f.sampler->data().cutPoints[0][1] -
                     f.sampler->data().cutPoints[0][0];
    for (size_t i = 0; i < n; ++i) shifted[i] = f.x[i] + 1.5 * spacing;
    int numTried = 0, numTaken = 0;
    bool isRightAnswer = true, isMoved = true, isPutBack = true;
    f.runUntil([&] {
      RefreshFixture unforced, forced;
      SamplerStateData state;
      f.sampler->getState(state);
      isRightAnswer &= unforced.sampler->setState(state, nullptr) &&
                       forced.sampler->setState(state, nullptr);
      const size_t numSplits = f.numSplits();
      const RefreshFixture::Image before = unforced.image();
      const bool isTaken =
        unforced.sampler->updatePredictor(shifted.data(), &column, 1, false,
                                          true, SplitPlacement::byValue) ==
        PredictorUpdateResult::accepted;
      isRightAnswer &=
        forced.sampler->updatePredictor(shifted.data(), &column, 1, true, true,
                                        SplitPlacement::byValue) ==
          PredictorUpdateResult::accepted &&
        isTaken == (forced.numSplits() == numSplits);
      if (isTaken) {
        size_t numMoved = 0;
        isMoved &= unforced.numSplits() == numSplits &&
                   nearest(unforced, before, &numMoved) && numMoved > 0 &&
                   splitsStand(*unforced.sampler, 0);
        ++numTaken;
      } else {
        isPutBack &= unforced.unchangedFrom(before);
      }
      return ++numTried >= 20 && numTaken > 0;
    });
    check(isRightAnswer,
          "refresh by value: unforced, taken where forcing it merges nothing "
          "and only there");
    check(numTaken > 0 && isMoved,
          "refresh by value: unforced, taken with every split moved");
    check(isPutBack, "refresh by value: unforced, a refusal puts all back");
  }
  {  // unforced, shifted far past the old grid: every threshold lies below
     // the new points, a split under the left side of another has no point
     // left, and the trees are put back with the grid
    RefreshFixture f;
    check(f.runUntil([&] {
            const auto lastCut =
              static_cast<int32_t>(f.sampler->data().numCuts[0]) - 1;
            for (const SplitAt& split : splitsOnColumn(*f.sampler, 0)) {
              int32_t left, right;
              liveTree(*f.sampler, split.tree)
                .splitInterval(f.sampler->data(), split.node, 0, &left, &right);
              if (right < lastCut) return true;
            }
            return false;
          }),
          "refresh by value: a split lies under the left side of another");
    for (size_t i = 0; i < n; ++i) shifted[i] = f.x[i] + 10.0;
    RefreshFixture::Image before = f.image();
    check(f.sampler->updatePredictor(shifted.data(), &column, 1, false, true,
                                     SplitPlacement::byValue) ==
            PredictorUpdateResult::rolledBack,
          "refresh by value: an unforced refresh the trees cannot hold "
          "rolls back");
    check(f.unchangedFrom(before),
          "refresh by value: the rollback restores points, counts, codes "
          "and every split");
    Results empty;
    f.sampler->run(5, 0, empty);
    SamplerStateData after;
    f.sampler->getState(after);
    check(restoresExactly(*f.sampler, after),
          "refresh by value: the sampler runs on after the rollback");
  }
  {  // setCutPoints takes the same choice: onto the first fifty of a hundred
     // points' values, by value each threshold keeps its value where the
     // grid still holds it
    RefreshFixture f, twin;
    std::vector<double> half;
    for (size_t k = 0; k < 100; k += 2)
      half.push_back(f.sampler->data().cutPoints[0][k]);
    const double* grids[] = { half.data() };
    std::uint32_t count = 50;
    RefreshFixture::Image before = f.image();
    f.sampler->setCutPoints(grids, &count, &column, 1, f.x.data(),
                            SplitPlacement::byValue);
    size_t numMoved = 0;
    check(nearest(f, before, &numMoved) && numMoved > 0 &&
            splitsStand(*f.sampler, 0),
          "setCutPoints by value: each surviving split is on the given point "
          "nearest its threshold");
    twin.sampler->setCutPoints(grids, &count, &column, 1, twin.x.data());
    bool rescaled = splitsStand(*twin.sampler, 0);
    for (const SplitAt& split : splitsOnColumn(*twin.sampler, 0))
      for (const SplitAt& b : before.splits)
        if (b.tree == split.tree && b.node == split.node) {
          int32_t left, right;
          liveTree(*twin.sampler, split.tree)
            .splitInterval(twin.sampler->data(), split.node, 0, &left, &right);
          int32_t target = b.position / 2;  // floor((2 i + 1) 50 / 200)
          target = target < left ? left : (target > right ? right : target);
          rescaled &= split.position == target;
        }
    check(rescaled,
          "setCutPoints by position: a halved grid halves every position");
    // an unchanged count keeps every position, whatever the points
    RefreshFixture same;
    std::vector<double> moved(same.sampler->data().cutPoints[0]);
    for (double& cut : moved) cut += 0.25;
    const double* movedGrids[] = { moved.data() };
    count = 100;
    RefreshFixture::Image sameBefore = same.image();
    same.sampler->setCutPoints(movedGrids, &count, &column, 1, same.x.data());
    bool kept = true;
    for (const SplitAt& split : splitsOnColumn(*same.sampler, 0))
      for (const SplitAt& b : sameBefore.splits)
        if (b.tree == split.tree && b.node == split.node)
          kept &= split.position == b.position;
    check(kept, "setCutPoints by position: an unchanged count keeps positions");
  }
  printf("ok: a refresh by value moves splits to the nearest point\n");
}

static void testSetCutPoints(ext_rng* rng) {
  const size_t n = 200;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  std::unique_ptr<ConstantLeafSampler> samplerPtr = makeBurnedInSampler(x, y, n, rng);
  ConstantLeafSampler& sampler(*samplerPtr);

  // shrink column 0 to three cuts: codes re-quantize, out-of-range splits
  // collapse, and the fit identity holds
  double newCuts[] = {0.25, 0.5, 0.75};
  std::uint32_t numNewCuts = 3;
  const double* cutsByColumn[] = {newCuts};
  size_t columnIndex = 0;
  sampler.setCutPoints(cutsByColumn, &numNewCuts, &columnIndex, 1, x.data());

  check(sampler.data().numCuts[0] == 3, "setCutPoints installs the new count");
  bool codesMatch = true;
  for (size_t i = 0; i < n; ++i)
    codesMatch &= sampler.data().codeAt(0, i) == sampler.data().codeFor(0, x[i]);
  check(codesMatch, "setCutPoints re-quantizes the column");

  bool occupied = true;
  for (size_t t = 0; t < 25; ++t)
    occupied &= sampler.chain(0).tree(t).bottomNodesAreOccupied();
  check(occupied, "setCutPoints leaves no empty leaves");

  bool fitIdentity = true;
  std::vector<double> totals = forestTotals(sampler, 0);
  for (size_t i = 0; i < n && fitIdentity; i += 37) {
    double total = 0.0;
    for (size_t t = 0; t < 25; ++t)
      total += TestPeer::treeFits(sampler.chain(0))[t * n + i];
    fitIdentity = std::fabs(total - totals[i]) < 1e-10;
  }
  check(fitIdentity, "setCutPoints keeps the fit identity");

  std::vector<double> sigmaDraws(5);
  Results results;
  results.sigma = sigmaDraws.data();
  sampler.run(0, 5, results);
  bool sigmaFinite = true;
  for (double s : sigmaDraws) sigmaFinite &= std::isfinite(s) && s > 0.0;
  check(sigmaFinite, "sampler runs after setCutPoints");

  printf("ok: explicit setCutPoints\n");
}

// Stripping every column to zero cut points leaves the trees root-only with no
// available split variable anywhere. Birth/death must no-op each tree's move;
// unfixed, the forced birth draws a rule for invalidVariable and reads
// data.types out of bounds. A private rng and deterministic data leave both
// the shared ext_rng stream and the global runif01 state untouched, so the
// downstream suites' draws do not shift.
static void testDegenerateRootGuard() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 3000);

  const size_t n = 200;
  std::vector<double> x(n * 2), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i) / static_cast<double>(n);
    x[i + n] = static_cast<double>((i * 7) % n) / static_cast<double>(n);
    y[i] = 4.0 * (x[i] - 0.5) + 2.0 * x[i + n];
  }

  SamplerOptions options;
  options.numTrees = 25;
  ConstantLeafSampler sampler(x.data(), y.data(), n, size_t(2), nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);

  const double* noCuts[] = {nullptr, nullptr};
  std::uint32_t numCuts[] = {0, 0};
  size_t columns[] = {0, 1};
  sampler.setCutPoints(noCuts, numCuts, columns, 2, x.data());

  bool rootOnly = true;
  for (size_t t = 0; t < options.numTrees; ++t)
    rootOnly &= sampler.chain(0).tree(t).hasSingleNode();
  check(rootOnly, "zero cuts leave every tree at its root");

  std::vector<double> sigmaDraws(5);
  Results results;
  results.sigma = sigmaDraws.data();
  sampler.run(0, 5, results);
  bool sigmaFinite = true;
  for (double s : sigmaDraws) sigmaFinite &= std::isfinite(s) && s > 0.0;
  check(sigmaFinite, "sampler runs with every column at zero cuts");

  bool stillRoots = true;
  for (size_t t = 0; t < options.numTrees; ++t)
    stillRoots &= sampler.chain(0).tree(t).hasSingleNode();
  check(stillRoots, "degenerate trees stay root-only across the run");

  ext_rng_destroy(rng);
  printf("ok: degenerate root guard\n");
}

static void testMultiChainMutation() {
  const size_t n = 200, numChains = 2;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  std::vector<ext_rng*> rngs(numChains);
  for (size_t c = 0; c < numChains; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], 2000 + static_cast<uint_least32_t>(c));
  }

  SamplerOptions options;
  options.numTrees = 25;
  options.numChains = numChains;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr, ResponseFamily::gaussian,
                         1.0, 3.0, 0.37804942330213542, options, rngs.data());
  Results empty;
  sampler.run(100, 0, empty);

  std::vector<xint_t> codesBefore(storageDigest(sampler.data()));
  std::vector<double> fitsBefore[numChains] = {
    TestPeer::treeFits(sampler.chain(0)), TestPeer::treeFits(sampler.chain(1))};

  // the transaction spans chains: degenerate predictors roll back everywhere
  std::vector<double> xConstant(n * 2, 0.5);
  check(sampler.setPredictor(xConstant.data(), false, false) ==
          PredictorUpdateResult::rolledBack,
        "multi-chain degenerate setPredictor rejected");
  check(storageDigest(sampler.data()) == codesBefore,
        "multi-chain rollback restores codes");
  bool fitsUntouched = true, occupied = true;
  for (size_t c = 0; c < numChains; ++c) {
    fitsUntouched &= TestPeer::treeFits(sampler.chain(c)) == fitsBefore[c];
    for (size_t t = 0; t < 25; ++t)
      occupied &= sampler.chain(c).tree(t).bottomNodesAreOccupied();
  }
  check(fitsUntouched, "multi-chain rollback leaves every chain's fits");
  check(occupied, "multi-chain rollback leaves valid partitions");

  // per-observation guard consults every chain's occupancy
  std::vector<double> extreme(n, 10.0);
  std::unique_ptr<bool[]> installed(new bool[n]);
  check(sampler.updatePredictorPerObservation(extreme.data(), 0,
                                              installed.get()),
        "multi-chain per-observation update finalizes");
  size_t numInstalled = 0;
  for (size_t i = 0; i < n; ++i) numInstalled += installed[i] ? 1 : 0;
  check(numInstalled > 0 && numInstalled < n,
        "multi-chain per-observation update is partial");
  occupied = true;
  for (size_t c = 0; c < numChains; ++c)
    for (size_t t = 0; t < 25; ++t)
      occupied &= sampler.chain(c).tree(t).bottomNodesAreOccupied();
  check(occupied, "multi-chain per-observation update keeps leaves occupied");

  std::vector<double> sigmaDraws(5 * numChains);
  Results results;
  results.sigma = sigmaDraws.data();
  sampler.run(0, 5, results);
  bool sigmaFinite = true;
  for (double s : sigmaDraws) sigmaFinite &= std::isfinite(s) && s > 0.0;
  check(sigmaFinite, "multi-chain sampler runs after mutation");

  for (size_t c = numChains; c > 0; --c) ext_rng_destroy(rngs[c - 1]);

  printf("ok: multi-chain mutation (%zu/%zu installed)\n", numInstalled, n);
}

static void testCategoricalMutation(ext_rng* rng) {
  const size_t n = 200;
  std::vector<double> x(n * 2), y(n);
  const double categoryMeans[] = {2.0, -1.0, 3.0, 0.0};
  for (size_t i = 0; i < n; ++i) {
    size_t category = i % 4;
    x[i] = static_cast<double>(category);
    x[i + n] = runif01();
    y[i] = categoryMeans[category] + 2.0 * x[i + n] +
           0.3 * (runif01() - 0.5);
  }

  SamplerOptions options;
  options.numTrees = 25;
  ColumnKind types[] = {ColumnKind::categorical, ColumnKind::numeric};
  options.predictors.columnTypes = types;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                         ResponseFamily::gaussian, 1.0, 3.0,
                         0.37804942330213542, options, &rng);
  Results empty;
  sampler.run(100, 0, empty);

  // identity swap accepted; out-of-range category codes refused untouched
  std::vector<double> xCopy(x);
  check(sampler.setPredictor(xCopy.data(), false, false) ==
          PredictorUpdateResult::accepted,
        "categorical identity setPredictor accepted");
  std::vector<double> xBad(x);
  xBad[3] = 9.0;
  std::vector<xint_t> codesBefore(storageDigest(sampler.data()));
  check(sampler.setPredictor(xBad.data(), false, false) ==
          PredictorUpdateResult::invalidCutPoints,
        "out-of-range category code refused");
  check(storageDigest(sampler.data()) == codesBefore,
        "refusal mutates nothing");

  // permuting the categories of some observations is transactional
  std::vector<double> permuted(xCopy.begin(), xCopy.begin() + n);
  for (size_t i = 0; i < n; i += 3)
    permuted[i] = static_cast<double>((static_cast<size_t>(permuted[i]) + 1) % 4);
  size_t columnIndex = 0;
  PredictorUpdateResult result =
    sampler.updatePredictor(permuted.data(), &columnIndex, 1, false, false);
  check(result == PredictorUpdateResult::accepted ||
          result == PredictorUpdateResult::rolledBack,
        "categorical column update is transactional");

  // per-observation updates route through the mask logic
  std::vector<double> newColumn(n);
  for (size_t i = 0; i < n; ++i)
    newColumn[i] = static_cast<double>((i + 1) % 4);
  std::unique_ptr<bool[]> installed(new bool[n]);
  check(sampler.updatePredictorPerObservation(newColumn.data(), 0,
                                              installed.get()),
        "categorical per-observation update finalizes");

  bool occupied = true;
  for (size_t t = 0; t < 25; ++t)
    occupied &= sampler.chain(0).tree(t).bottomNodesAreOccupied();
  check(occupied, "categorical mutation keeps leaves occupied");

  // whole-data replacement with a resize keeps category counts fixed
  const size_t n2 = 260;
  std::vector<double> x2(n2 * 2), y2(n2);
  for (size_t i = 0; i < n2; ++i) {
    size_t category = i % 4;
    x2[i] = static_cast<double>(category);
    x2[i + n2] = runif01();
    y2[i] = categoryMeans[category] + 2.0 * x2[i + n2] +
            0.3 * (runif01() - 0.5);
  }
  // a test matrix carrying a value that is not an existing level code refuses
  // the WHOLE call: the alternative it replaces was new training values beside
  // a silently dropped test set, which no caller can detect
  std::vector<double> badTest(4);
  badTest[0] = 4.0;  // one level past the column's table
  badTest[1] = 0.0;
  badTest[2] = 0.5;
  badTest[3] = 0.5;
  size_t oldObservations = sampler.numObservations();
  check(!sampler.setData(x2.data(), y2.data(), n2, nullptr, nullptr,
                         badTest.data(), 2),
        "setData refuses a test matrix outside the level table");
  check(sampler.numObservations() == oldObservations,
        "a refused setData leaves the sampler's own data in place");
  check(!sampler.setTestPredictors(badTest.data(), 2) &&
          sampler.data().numTestObservations == 0,
        "setTestPredictors says so when it does not take the test rows");
  badTest[0] = 3.0;
  check(sampler.setTestPredictors(badTest.data(), 2) &&
          sampler.data().numTestObservations == 2 &&
          sampler.setTestPredictors(nullptr, 0) &&
          sampler.data().numTestObservations == 0,
        "setTestPredictors takes rows that hold level codes, and no rows");
  check(sampler.setData(x2.data(), y2.data(), n2, nullptr, nullptr, nullptr,
                        0),
        "categorical setData ingests the replacement");
  check(sampler.numObservations() == n2 &&
          sampler.data().categoryCounts[0] == 4,
        "categorical setData resizes and keeps categories");
  occupied = true;
  for (size_t t = 0; t < 25; ++t)
    occupied &= sampler.chain(0).tree(t).bottomNodesAreOccupied();
  check(occupied, "categorical setData leaves no empty leaves");

  std::vector<double> sigmaDraws(5);
  Results results;
  results.sigma = sigmaDraws.data();
  sampler.run(0, 5, results);
  bool sigmaFinite = true;
  for (double s : sigmaDraws) sigmaFinite &= std::isfinite(s) && s > 0.0;
  check(sigmaFinite, "sampler runs after categorical mutation");

  printf("ok: categorical mutation\n");
}

// An ordered factor's grid is its level table, so the mutation surface holds
// it to that table on BOTH cut-refresh settings: a value off the table is
// refused whether or not the caller asked for a refresh, and a refresh that
// is asked for leaves the midpoints in place rather than re-cutting over the
// replacement's own range.
static void testOrderedFactorMutation(ext_rng* rng) {
  const size_t n = 200;
  const std::uint32_t numLevels = 8;
  std::vector<double> x(n * 2), y(n);
  for (size_t i = 0; i < n; ++i) {
    std::uint32_t level = static_cast<std::uint32_t>(i) % numLevels;
    x[i] = static_cast<double>(level);
    x[i + n] = runif01();
    y[i] = 0.4 * static_cast<double>(level) + 2.0 * x[i + n] +
           0.3 * (runif01() - 0.5);
  }

  SamplerOptions options;
  options.numTrees = 25;
  ColumnKind types[] = {ColumnKind::orderedFactor, ColumnKind::numeric};
  options.predictors.columnTypes = types;
  options.maxNumCutsPerVariable = nullptr;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                         ResponseFamily::gaussian, 1.0, 3.0,
                         0.37804942330213542, options, &rng);
  Results empty;
  sampler.run(100, 0, empty);
  std::vector<double> originalCuts(sampler.data().cutPoints[0]);
  check(sampler.data().numCuts[0] == numLevels - 1,
        "the ordered factor carries one cut per level boundary");

  // a value off the level table is refused on both settings, mutating nothing
  std::vector<double> xBad(x);
  xBad[3] = static_cast<double>(numLevels);
  std::vector<xint_t> codesBefore(storageDigest(sampler.data()));
  check(sampler.setPredictor(xBad.data(), false, false) ==
          PredictorUpdateResult::invalidCutPoints &&
        sampler.setPredictor(xBad.data(), false, true) ==
          PredictorUpdateResult::invalidCutPoints,
        "an off-table level code is refused with and without cut refresh");
  check(storageDigest(sampler.data()) == codesBefore,
        "the refusal mutates nothing");

  // a refresh over a replacement spanning half the table keeps the midpoints
  std::vector<double> narrowed(x);
  for (size_t i = 0; i < n; ++i)
    narrowed[i] = static_cast<double>(static_cast<std::uint32_t>(i) % 3u);
  PredictorUpdateResult result =
    sampler.setPredictor(narrowed.data(), true, true);
  check(result == PredictorUpdateResult::accepted,
        "a forced update over a subset of the levels is accepted");
  check(sampler.data().cutPoints[0] == originalCuts &&
          sampler.data().numCuts[0] == numLevels - 1,
        "the refresh keeps the level midpoints rather than re-cutting");

  std::vector<double> sigmaDraws(5);
  Results results;
  results.sigma = sigmaDraws.data();
  sampler.run(0, 5, results);
  bool sigmaFinite = true;
  for (double s : sigmaDraws) sigmaFinite &= std::isfinite(s) && s > 0.0;
  check(sigmaFinite, "sampler runs after ordered-factor mutation");

  printf("ok: ordered factor mutation\n");
}

/// A change's log ratio on a single-precision residual does not move with the
/// rounding of the sums it is given. A million rows are all at 1/3, where the
/// score of one leaf over them is 5.5e6, and the sums of the split in place are
/// off by what a pass in single precision leaves there, 5e-7 of themselves.
/// Every row has weight \p weight.
static void testSingleScoreDropsSharedRounding(double weight) {
  const size_t n = 1000000;
  const double z = 1.0 / 3.0, sigma = 0.1, k = 2.0;
  const ConstantGaussianLeaf leaf{0.058};
  std::vector<double> x(4);
  for (size_t i = 0; i < x.size(); ++i) x[i] = static_cast<double>(i);
  ColumnStore store;
  built(store.build(x.data(), x.size(), 1, 3));
  CGMTreePrior prior;
  MoveScratch scratch;
  const MoveContext ctx{store,   prior, 0.5, 0.1, 0.0, 0.0, 0.5,
                        nullptr, k,     scratch};

  Tree tree;
  tree.initialize(n);
  const auto score = [&]<typename ResidT>(ResidT) {
    return logLikelihoodForBranch(ctx, leaf, tree, 0, nullptr,
                                  static_cast<const ResidT*>(nullptr), sigma)
      .logLikelihood;
  };
  const auto marginal = [&](double count) {
    return leaf.logIntegratedLikelihood(k, sigma * sigma, weight * count,
                                        weight * count * z);
  };
  const auto sumsOf = [&](double count, double rounding) {
    return RowSums{weight * count, weight * count * z * (1.0 + rounding)};
  };

  tree.at(0).setSums(sumsOf(n, 5e-7));
  check(score(0.0f) == 0.0, "single: a lone leaf scores 0");
  check(score(0.0) != 0.0, "double: a lone leaf scores its own marginal");

  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(1);
  tree.splitLeaf(0, rule);
  const int32_t left = tree.at(0).leftChild;
  const auto splitAt = [&](double share, double rounding) {
    const double onLeft = share * static_cast<double>(n);
    tree.setChildCounts(0, static_cast<size_t>(onLeft));
    tree.at(left).setSums(sumsOf(onLeft, rounding));
    tree.at(left + 1).setSums(
      sumsOf(static_cast<double>(n) - onLeft, rounding));
  };
  const double exact = marginal(5e5) + marginal(5e5) - marginal(3e5) -
                       marginal(7e5);
  const auto ratio = [&](auto type) {
    splitAt(0.3, 5e-7);
    const double inPlace = score(type);
    splitAt(0.5, 0.0);
    return score(type) - inPlace;
  };
  check(std::fabs(ratio(0.0f) - exact) < 1e-3,
        "single: a change's ratio is free of its sums' shared rounding");
  check(std::fabs(ratio(0.0) - exact) > 1.0,
        "the fixture's rounding is one a ratio of plain scores keeps");
  printf("ok: a single-precision score takes off its own leaves' total\n");
}

/// The same of a monotone birth: the one leaf taken off is held between the same
/// frozen neighbors as the leaves scored. The root's split on an increasing
/// column leaves \p below frozen under the leaf that splits, whose million rows
/// are all at 1/3: far below them, or above where the one leaf of a free
/// response would leave an error. The new split is on that column or on a free
/// one.
static void testSingleMonotoneScoreIsBounded() {
  const size_t n = 1000000, levels = 8;
  const double z = 1.0 / 3.0, sigma = 0.1, k = 2.0;
  std::vector<double> x(2 * levels);
  for (size_t i = 0; i < x.size(); ++i) x[i] = static_cast<double>(i % levels);
  ColumnStore store;
  built(store.build(x.data(), levels, 2, 7));
  MonotoneConstantGaussianLeaf leaf;
  leaf.scale = 0.058;
  leaf.data = &store;
  leaf.directions = {1, 0};
  leaf.cInflation = std::sqrt(std::numbers::pi / (std::numbers::pi - 1.0));
  CGMTreePrior prior;
  MoveScratch scratch;
  MoveContext ctx{store,   prior, 1.0, 0.0, 0.0, 0.0, 0.5,
                  nullptr, k,     scratch};
  const auto sumsOf = [&](double count, double rounding) {
    return RowSums{count, count * z * (1.0 + rounding)};
  };
  const auto freeLeaf = [&](double rounding) {
    const RowSums sums = sumsOf(static_cast<double>(n), rounding);
    return ConstantGaussianLeaf{leaf.scale}.logIntegratedLikelihood(
      k, sigma * sigma, sums.weight, sums.response);
  };

  Tree tree;
  std::vector<double> mu(16, 0.0);
  ctx.leafParams = mu.data();
  const auto split = [&](int32_t node, int32_t column, int32_t cut) {
    Rule rule;
    rule.variableIndex = column;
    rule.setSplitIndex(cut);
    tree.splitLeaf(node, rule);
    return tree.at(node).leftChild;
  };
  const auto score = [&]<typename ResidT>(ResidT, int32_t node) {
    return logLikelihoodForBranch(ctx, leaf, tree, node, nullptr,
                                  static_cast<const ResidT*>(nullptr), sigma)
      .logLikelihood;
  };
  for (const double below : {-9.0, 0.4})
    for (const int32_t column : {0, 1}) {
      // the log ratio of the birth, its one leaf's sums as a pass leaves them
      const auto ratio = [&](auto type, double rounding) {
        tree.initialize(2 * n);
        const int32_t frozen = split(0, 0, 2), node = frozen + 1;
        tree.setChildCounts(0, n);
        mu[frozen] = below;
        tree.at(node).setSums(sumsOf(static_cast<double>(n), rounding));
        const double before = score(type, node);
        if constexpr (std::is_same_v<decltype(type), float>)
          check(before == 0.0, "single, monotone: a lone leaf scores 0");
        const int32_t left = split(node, column, 5);
        tree.setChildCounts(node, 3 * n / 10);
        tree.at(left).setSums(sumsOf(3e5, 0.0));
        tree.at(left + 1).setSums(sumsOf(7e5, 0.0));
        return score(type, node) - before;
      };
      const double exact = ratio(0.0, 0.0), plain = ratio(0.0, 5e-7);
      check(std::fabs(ratio(0.0f, 5e-7) - exact) < 1e-3,
            "single, monotone: a birth's ratio is free of its sums' rounding");
      check(std::fabs(plain - exact) > 1.0,
            "the fixture's rounding is one a ratio of plain scores keeps");
      if (below > z)
        check(std::fabs(plain + freeLeaf(5e-7) - freeLeaf(0.0) - exact) > 0.1,
              "and one a free leaf's score does not take off");
    }

  // two leaves on the free column, the one bounded from below past where the
  // other is from above: together they have no room, and apart they do
  tree.initialize(3 * n);
  const int32_t low = split(0, 0, 2), rest = low + 1;
  tree.setChildCounts(0, n);
  const int32_t node = split(rest, 0, 5), high = node + 1;
  tree.setChildCounts(rest, n);
  const int32_t lowPair = split(low, 1, 3);
  tree.setChildCounts(low, n / 2);
  const int32_t highPair = split(high, 1, 3);
  tree.setChildCounts(high, n / 2);
  mu[lowPair] = 0.5;
  mu[lowPair + 1] = -9.0;
  mu[highPair] = 9.0;
  mu[highPair + 1] = 0.1;
  tree.at(node).setSums(sumsOf(static_cast<double>(n), 0.0));
  check(score(0.0f, node) == -HUGE_VAL,
        "single, monotone: a leaf with no room is refused");
  const int32_t left = split(node, 1, 3);
  tree.setChildCounts(node, n / 2);
  tree.at(left).setSums(sumsOf(5e5, 0.0));
  tree.at(left + 1).setSums(sumsOf(5e5, 0.0));
  check(std::isfinite(score(0.0f, node)) &&
          score(0.0f, node) == score(0.0, node),
        "single, monotone: and nothing is taken off where one has none");
  printf("ok: a single-precision monotone score takes off a bounded leaf's\n");
}

// ---------------------------------------------------------------------------
// The empty-leaf veto counts MEMBERS, whatever weight they carry. A leaf all
// of whose rows carry weight zero is in the design and not in the likelihood:
// its branch is legal and it adds exactly 0 to the branch's score, so a chain
// driven under such weights does settle on one. A leaf NO row reaches is
// refused with or without weights, and with no weight vector the score is the
// same decision and the same arithmetic it has always been
// (docs/design/empty-leaf-veto.md). A local generator leaves the shared stream
// untouched for the suites that follow.
// ---------------------------------------------------------------------------
static void testEmptyLeafVetoCountsMembers() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20260812u);
  const size_t n = 256, p = 2;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % 8) / 8.0;              // x0: codes 0..7
    x[i + n] = static_cast<double>((i / 8) % 8) / 8.0;    // x1: codes 0..7
    y[i] = 2.0 * x[i] - x[i + n] + 0.1 * static_cast<double>(i % 3);
  }
  ColumnStore store;
  built(store.build(x.data(), n, p, 7));

  // the lowest cut of x0 isolates the code-0 rows; weight zero exactly there
  std::vector<double> zeroed(n, 1.0);
  for (size_t i = 0; i < n; ++i)
    if (i % 8 == 0) zeroed[i] = 0.0;

  CGMTreePrior prior;
  prior.base = 0.95;
  prior.power = 2.0;
  ConstantGaussianLeaf leaf{0.5};
  MoveScratch scratch;
  const double sigma = 0.7, k = 2.0;

  RowedTree tree;
  auto buildSplit = [&](const double* weights) {
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), weights);
    Rule rule;
    rule.variableIndex = 0;
    rule.setSplitIndex(0);
    tree.birth(store, 0, rule, y.data(), weights);
  };

  buildSplit(zeroed.data());
  int32_t left = tree.at(0).leftChild;
  check(tree.at(left).numObservations == n / 8,
        "veto fixture: the zero-weight leaf is occupied by count");
  check(tree.at(left).sumWeights == 0.0,
        "veto fixture: the zero-weight leaf holds no weight");

  MoveContext zeroCtx{store,      prior, 0.5, 0.1, 0.0, 0.0, 0.5,
                      zeroed.data(), k,   scratch};
  BranchScore zeroScore = logLikelihoodForBranch(
    zeroCtx, leaf, tree, 0, tree.rowsAt(0), y.data(), sigma);
  check(!zeroScore.empty,
        "a leaf of only zero-weight rows does not veto its branch");
  check(zeroScore.logLikelihood ==
          leaf.logIntegratedLikelihoodForNode(tree, y.data(), zeroed.data(), k,
                                              sigma * sigma, left + 1),
        "such a leaf adds exactly 0: the branch scores its sibling alone");

  // the no-weights path: the same branch, scored with no weight vector, is
  // bitwise the sum of its leaves' marginals
  buildSplit(nullptr);
  MoveContext nullCtx{store,   prior, 0.5, 0.1, 0.0, 0.0, 0.5,
                      nullptr, k,     scratch};
  std::vector<int32_t> bottoms;
  tree.fillBottom(0, bottoms);
  double reference = 0.0;
  for (int32_t b : bottoms)
    reference +=
      leaf.logIntegratedLikelihoodForNode(tree, y.data(), nullptr, k,
                                          sigma * sigma, b);
  BranchScore nullScore = logLikelihoodForBranch(
    nullCtx, leaf, tree, 0, tree.rowsAt(0), y.data(), sigma);
  check(!nullScore.empty && nullScore.logLikelihood == reference,
        "the no-weights branch score is bitwise the leaf marginals");

  // a leaf no row reaches vetoes its branch, with no weights and under them
  Node saved = tree.at(left);
  tree.at(left).numObservations = 0;  // strand the leaf outright
  check(tree.leafIsEmpty(left) && !tree.bottomNodesAreOccupied() &&
          logLikelihoodForBranch(nullCtx, leaf, tree, 0, tree.rowsAt(0),
                                 y.data(), sigma)
            .empty &&
          logLikelihoodForBranch(zeroCtx, leaf, tree, 0, tree.rowsAt(0),
                                 y.data(), sigma)
            .empty,
        "a member-empty leaf vetoes its branch whatever the weights");
  tree.at(left) = saved;

  // what a move chain does under those weights: it keeps every leaf occupied
  // and, non-vacuously, it does settle on leaves of only zero-weight rows
  auto driveChain = [&](const double* weights) {
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), weights);
    MoveContext ctx{store, prior, 0.5, 0.1, 0.0, 0.0, 0.5, weights, k, scratch};
    size_t weightless = 0, memberEmpty = 0, accepted = 0;
    for (int iter = 0; iter < 4000; ++iter) {
      bool stepTaken = false;
      StepType stepType;
      metropolisJumpForTree(ctx, leaf, rng, tree, tree.rows(), y.data(), sigma,
                            &stepTaken, &stepType);
      accepted += stepTaken ? 1 : 0;
      bottoms.clear();
      tree.fillBottom(0, bottoms);
      for (int32_t b : bottoms)
        memberEmpty += tree.at(b).numObservations == 0 ? 1 : 0;
      weightless +=
        countWeightlessLeaves(tree, tree.leafOfRows(), zeroed.data());
    }
    return std::array<size_t, 3>{weightless, memberEmpty, accepted};
  };

  auto weighted = driveChain(zeroed.data());
  check(weighted[2] > 0, "the weighted move chain moves");
  check(weighted[1] == 0, "no accepted move leaves a leaf no row reaches");
  check(weighted[0] > 0,
        "accepted moves do leave leaves of only zero-weight rows");
  auto counted = driveChain(nullptr);
  check(counted[1] == 0, "nor does one with no weights installed");

  ext_rng_destroy(rng);
  printf("ok: empty-leaf veto counts members (%zu leaves of only zero-weight "
         "rows held over 4000 moves under the weights, %zu with none "
         "installed)\n",
         weighted[0], counted[0]);
}

// ---------------------------------------------------------------------------
// Weights do not ride the tree, so a vector installed on a GROWN tree can
// leave leaves that hold only zero-weight rows. Those are legal leaves: the
// structure keeps moving, at constant likelihood where every row is zeroed,
// no acceptance ratio is NaN and no move installs a member-empty leaf. Total
// zeroing is the all-zeros mask; the partial arm is the install a masking host
// makes every sweep.
// ---------------------------------------------------------------------------
static void testZeroWeightTreeKeepsMoving() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20260817u);
  // continuous predictors on a fine grid: a cut interval is constrained by the
  // ancestors, never by occupancy, so a small node here has cuts on both sides
  // of its whole member set and MEMBER-empty proposals are common, which is
  // what makes their refusal testable
  const size_t n = 256, p = 2;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = ext_rng_simulateContinuousUniform(rng);
    x[i + n] = ext_rng_simulateContinuousUniform(rng);
    y[i] = 2.0 * x[i] - x[i + n] + 0.1 * ext_rng_simulateStandardNormal(rng);
  }
  ColumnStore store;
  built(store.build(x.data(), n, p, 40));

  CGMTreePrior prior;
  prior.base = 0.95;
  prior.power = 1.5;
  ConstantGaussianLeaf leaf{2.0};
  MoveScratch scratch;
  const double sigma = 0.25, k = 2.0;
  RowedTree tree;

  std::vector<double> ones(n, 1.0), zeros(n, 0.0);

  // every arm starts from the same tree, grown under positive weights
  auto growTree = [&](unsigned seed) {
    ext_rng_setSeed(rng, seed);
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), ones.data());
    MoveContext ctx{store,       prior, 0.5, 0.1, 0.0, 0.0, 0.5,
                    ones.data(), k,     scratch};
    for (int iter = 0; iter < 3000; ++iter) {
      bool stepTaken = false;
      StepType stepType;
      metropolisJumpForTree(ctx, leaf, rng, tree, tree.rows(), y.data(), sigma,
                            &stepTaken, &stepType);
    }
  };

  struct Driven {
    size_t nanAlpha = 0;
    size_t structureChanges = 0;
    size_t memberEmpty = 0;
    size_t weightlessSweeps = 0;  // sweeps ending with a zero-weight-only leaf
  };
  auto drive = [&](const double* weights, int iterations) {
    MoveContext ctx{store, prior, 0.5, 0.1, 0.0, 0.0, 0.5, weights, k, scratch};
    tree.sumLeavesUnder(0, y.data(), weights);
    Driven driven;
    std::uint64_t signature = treeStructureSignature(tree);
    std::vector<int32_t> bottoms;
    for (int iter = 0; iter < iterations; ++iter) {
      bool stepTaken = false;
      StepType stepType;
      double alpha =
        metropolisJumpForTree(ctx, leaf, rng, tree, tree.rows(), y.data(),
                              sigma, &stepTaken, &stepType);
      if (std::isnan(alpha)) ++driven.nanAlpha;
      std::uint64_t next = treeStructureSignature(tree);
      if (next != signature) {
        ++driven.structureChanges;
        signature = next;
      }
      bottoms.clear();
      tree.fillBottom(0, bottoms);
      for (int32_t b : bottoms)
        if (tree.at(b).numObservations == 0) ++driven.memberEmpty;
      if (countWeightlessLeaves(tree, tree.leafOfRows(), weights) > 0)
        ++driven.weightlessSweeps;
    }
    return driven;
  };

  // ---- every row zeroed: the tree moves under its prior ----
  growTree(20260818u);
  check(!tree.hasSingleNode(), "the zeroed-tree fixture grows past the root");
  std::vector<int32_t> grownBottoms;
  tree.fillBottom(0, grownBottoms);
  Driven zeroed = drive(zeros.data(), 2000);
  check(zeroed.nanAlpha == 0,
        "a wholly zeroed tree reports no NaN acceptance probability");
  check(zeroed.structureChanges > 0, "a wholly zeroed tree keeps moving");
  check(zeroed.memberEmpty == 0,
        "no move installs a member-empty leaf under an all-zero vector");

  // ---- partially zeroed: every third leaf loses all its weight ----
  growTree(20260819u);
  std::vector<double> partial(n, 1.0);
  std::vector<int32_t> toZero;
  tree.fillBottom(0, toZero);
  for (size_t b = 0; b < toZero.size(); b += 3) {
    for (index_t i : tree.rowsUnder(toZero[b])) partial[i] = 0.0;
  }
  size_t zeroedLeaves =
    countWeightlessLeaves(tree, tree.leafOfRows(), partial.data());
  check(zeroedLeaves > 0,
        "non-vacuity: the vector leaves leaves of only zero-weight rows");
  Driven partialDriven = drive(partial.data(), 2000);
  check(partialDriven.nanAlpha == 0,
        "a partially zeroed tree reports no NaN acceptance probability");
  check(partialDriven.structureChanges > 0,
        "a partially zeroed tree keeps moving");
  check(partialDriven.memberEmpty == 0,
        "no move installs a member-empty leaf under a partial vector");
  check(partialDriven.weightlessSweeps > 0,
        "the chain does hold leaves of only zero-weight rows");

  ext_rng_destroy(rng);
  printf("ok: a zero-weight tree keeps moving (%zu leaves, %zu structure "
         "changes wholly zeroed; %zu leaves zeroed by the partial vector, %zu "
         "of 2000 moves ending with one)\n",
         grownBottoms.size(), zeroed.structureChanges, zeroedLeaves,
         partialDriven.weightlessSweeps);
}

// ---------------------------------------------------------------------------
// What a leaf of only zero-weight rows contributes, in closed form and on
// every leaf model: nothing to a branch comparison, and a value drawn from the
// prior.
//
// One binary split column carries exactly one cut, so the only rule the prior
// can draw halves the members and neither child can split again. From the
// root the birth step is forced and the reverse death is forced back, so the
// transition ratio is exactly 1 and the prior ratio is base / (1 - base).
// Under an all-zero weight vector every leaf of both branches is weightless
// and the likelihood ratio is exactly 1; under a vector zeroing one half the
// split's zero-weight child scores 0 and its sibling holds every weighted row
// the root does, so the ratio is 1 again to rounding. Either way prior x
// transition is the whole acceptance. A local generator leaves the shared
// stream untouched for the suites that follow.
// ---------------------------------------------------------------------------
static void testZeroWeightLeafContributesNothing() {
  const size_t n = 64, p = 1;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % 2);
    y[i] = 0.3 * x[i] + 0.01 * static_cast<double>(i) - 0.5;
  }
  ColumnStore store;
  // the store owns a raw copy of column 0, which the linear leaf below reads
  // as its covariate through rawColumn
  size_t leafGather[] = {0};
  built(store.build(x.data(), n, p, 1, false, nullptr, leafGather, 1));
  check(store.numCuts[0] == 1,
        "zero-weight fixture: the split column carries exactly one cut");

  std::vector<double> zeros(n, 0.0), half(n, 1.0);
  for (size_t i = 0; i < n; i += 2) half[i] = 0.0;  // the x = 0 rows
  const double sigma = 1.3, k = 2.0;
  ConstantGaussianLeaf constant{0.7};
  size_t covariates[] = {0};
  LinearGaussianLeaf linear;
  linear.scale = 0.7;
  linear.initialize(store, covariates, 1);
  ConstantVarianceLeaf variance{3.0, 0.8};
  MonotoneConstantGaussianLeaf monotone;
  monotone.scale = 0.7;
  monotone.data = &store;
  monotone.directions = {1};
  monotone.cInflation = std::sqrt(std::numbers::pi / (std::numbers::pi - 1.0));

  CGMTreePrior growPrior;  // birth arm: prior ratio 0.25 / 0.75
  growPrior.base = 0.25;
  growPrior.power = 2.0;
  CGMTreePrior prunePrior;  // death arm: the same ratio, inverted
  prunePrior.base = 0.75;
  prunePrior.power = 2.0;

  MoveScratch scratch;
  RowedTree tree;
  auto buildRoot = [&](const double* weights) {
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), weights);
  };
  auto buildSplit = [&](const double* weights) {
    buildRoot(weights);
    Rule rule;
    rule.variableIndex = 0;
    rule.setSplitIndex(0);
    tree.birth(store, 0, rule, y.data(), weights);
  };

  // ---- the resolution of a (current, proposal) pair ----
  double currentLogL, proposalLogL;
  resolveEmptyLeafVeto({false, -2.5}, {false, 4.25}, &currentLogL,
                       &proposalLogL);
  check(currentLogL == -2.5 && proposalLogL == 4.25,
        "two occupied branches pass both operands through unchanged");
  resolveEmptyLeafVeto({false, -2.5}, {true, 4.25}, &currentLogL,
                       &proposalLogL);
  check(currentLogL == -2.5 && proposalLogL == -HUGE_VAL,
        "a proposal holding an empty leaf loses outright");
  resolveEmptyLeafVeto({true, -2.5}, {false, 4.25}, &currentLogL,
                       &proposalLogL);
  check(currentLogL == -HUGE_VAL && proposalLogL == 4.25,
        "and so would a current branch holding one");
  // the one -HUGE_VAL pair that is not the veto: a constrained leaf model's
  // feasibility sentinel on both sides rejects rather than reporting NaN
  resolveEmptyLeafVeto({false, -HUGE_VAL}, {false, -HUGE_VAL}, &currentLogL,
                       &proposalLogL);
  check(currentLogL == 0.0 && proposalLogL == -HUGE_VAL,
        "two feasibility sentinels reject rather than differencing to NaN");

  // ---- the score: exactly 0 on every leaf model ----
  buildSplit(zeros.data());
  int32_t leftChild = tree.at(0).leftChild;
  check(tree.at(leftChild).numObservations == n / 2 &&
          tree.at(leftChild + 1).numObservations == n / 2,
        "zero-weight fixture: the one rule halves the members");
  MoveContext ctx{store,        growPrior, 1.0, 0.0, 0.0, 0.0, 0.5,
                  zeros.data(), k,         scratch};
  auto scoresZero = [&](const auto& leafModel) {
    BranchScore score = logLikelihoodForBranch(ctx, leafModel, tree, 0,
                                               tree.rowsAt(0), y.data(), sigma);
    return !score.empty && score.logLikelihood == 0.0;
  };
  check(scoresZero(constant) && scoresZero(linear) && scoresZero(variance),
        "a branch of zero-weight leaves is legal and scores exactly zero under "
        "the constant, linear and variance leaves");

  // the monotone leaf owns its branch marginal: two weightless leaves on a
  // constrained axis score the prior mass of their cone, P(lower <= upper) =
  // 1/2 with no neighbor to bound them. That mass is the tree's own
  // normalizer, which the move divides back out
  std::vector<double> mu(tree.nodes.size(), 0.0);
  ctx.leafParams = mu.data();
  BranchScore monotoneScore = logLikelihoodForBranch(
    ctx, monotone, tree, 0, tree.rowsAt(0), y.data(), sigma);
  check(!monotoneScore.empty,
        "a monotone branch of zero-weight leaves is legal too");
  checkNear(monotoneScore.logLikelihood, std::log(0.5), 1e-12,
            "and scores its prior cone");
  // a lone leaf's cone is bounded by its sibling's value, here 0: half again
  checkNear(monotone.logLikelihoodForBranchWithParams(
              tree, leftChild, k, sigma * sigma, mu.data()),
            std::log(0.5), 1e-12,
            "and one such leaf scores the prior mass below its sibling");

  // ---- the draw: a zero-weight leaf's value is a draw from its prior ----
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  auto reseed = [&]() { ext_rng_setSeed(rng, 20260822u); };
  reseed();
  double constantDraw = constant.drawFromPosteriorForNode(
    rng, tree, k, sigma * sigma, leftChild);
  reseed();
  checkNear(constantDraw, constant.drawFromPrior(rng, k), 1e-14,
            "the constant leaf's zero-weight draw is its prior draw");
  double linearDraw[2], linearPrior[2];
  reseed();
  linear.drawFromPosteriorForNode(rng, tree, tree.rowsAt(leftChild), y.data(),
                                  zeros.data(), k, sigma * sigma, leftChild,
                                  linearDraw);
  reseed();
  linear.drawFromPrior(rng, k, linearPrior);
  checkNear(linearDraw[0], linearPrior[0], 1e-13,
            "the linear leaf's zero-weight intercept is its prior draw");
  checkNear(linearDraw[1], linearPrior[1], 1e-13,
            "the linear leaf's zero-weight slope is its prior draw");
  reseed();
  double varianceDraw = variance.drawFromPosteriorForNode(
    rng, tree, k, sigma * sigma, leftChild);
  reseed();
  check(varianceDraw == variance.drawFromPrior(rng, k),
        "the variance leaf's zero-weight draw is its prior draw");

  // ---- the moves: prior x transition is the whole acceptance ----
  const double expected = 0.25 / 0.75;
  struct MoveOutcome {
    double alpha;
    bool stepTaken;
    bool wasBirth;
  };
  auto runBirth = [&](const auto& leafModel, const double* weights,
                      const double* response, double leafSigma, double leafK,
                      unsigned seed = 20260819u) {
    ext_rng_setSeed(rng, seed);
    buildRoot(weights);
    MoveContext armCtx{store,   growPrior, 1.0, 0.0, 0.0, 0.0, 0.5,
                       weights, leafK,     scratch};
    armCtx.leafParams = mu.data();  // read by the monotone leaf alone
    MoveOutcome out{0.0, false, false};
    out.alpha =
      birthOrDeathMove(armCtx, leafModel, rng, tree, tree.rows(), response,
                       leafSigma, &out.stepTaken, &out.wasBirth);
    return out;
  };

  MoveOutcome birth = runBirth(constant, zeros.data(), y.data(), sigma, k);
  check(birth.wasBirth, "the zero-weight birth arm takes a birth step");
  check(birth.alpha == expected,
        "a birth of zero-weight leaves accepts on prior x transition alone");
  std::vector<double> shifted(n);
  for (size_t i = 0; i < n; ++i) shifted[i] = 100.0 * y[i] + 7.0;
  check(runBirth(constant, zeros.data(), shifted.data(), sigma, k).alpha ==
          expected,
        "that acceptance does not read the response");
  check(runBirth(constant, zeros.data(), y.data(), 4.0 * sigma, 0.5 * k)
            .alpha == expected,
        "nor sigma or k");
  check(runBirth(linear, zeros.data(), y.data(), sigma, k).alpha == expected &&
          runBirth(variance, zeros.data(), y.data(), sigma, k).alpha ==
            expected,
        "nor the leaf model: linear and variance leaves agree exactly");

  // one half zeroed: the birth splits the weightless rows off, and is
  // accepted on its likelihood, which is the root's own
  checkNear(runBirth(constant, half.data(), y.data(), sigma, k).alpha,
            expected, 1e-12,
            "a birth isolating the zero-weight rows has likelihood ratio 1");
  checkNear(runBirth(linear, half.data(), y.data(), sigma, k).alpha, expected,
            1e-10, "under the linear leaf as well");
  checkNear(runBirth(variance, half.data(), y.data(), sigma, k).alpha,
            expected, 1e-12, "and under the variance leaf");
  // the monotone leaf reports its acceptance ahead of its normalizer, so the
  // closed form is not on offer: the same birth is legal and is taken
  bool monotoneBorn = false;
  for (unsigned seed = 1; seed <= 40 && !monotoneBorn; ++seed)
    monotoneBorn =
      runBirth(monotone, half.data(), y.data(), sigma, k, seed).stepTaken;
  check(monotoneBorn,
        "a monotone birth isolating the zero-weight rows is accepted");
  // and the isolated leaf's value is its prior, truncated below its sibling
  buildSplit(half.data());
  std::vector<int32_t> bottoms;
  tree.fillBottom(0, bottoms);
  mu[leftChild + 1] = 0.4;
  reseed();
  monotone.drawOneLeaf(rng, tree, leftChild, bottoms, nullptr, 0, k,
                       sigma * sigma, mu.data());
  reseed();
  checkNear(mu[leftChild],
            ext_rng_simulateUpperTruncatedNormal(
              rng, 0.0, monotone.priorSd(k, true), 0.4),
            1e-10, "the monotone leaf's zero-weight draw is its truncated prior");
  mu.assign(mu.size(), 0.0);

  // the death of a parent whose children are both weightless: the same closed
  // form with the prior inverted, 0.25 / 0.75 again at base = 0.75
  auto runDeath = [&](const auto& leafModel) {
    ext_rng_setSeed(rng, 20260820u);
    buildSplit(zeros.data());
    MoveContext armCtx{store,        prunePrior, 1.0, 0.0, 0.0, 0.0, 0.5,
                       zeros.data(), k,          scratch};
    MoveOutcome out{0.0, false, false};
    out.alpha =
      birthOrDeathMove(armCtx, leafModel, rng, tree, tree.rows(), y.data(),
                       sigma, &out.stepTaken, &out.wasBirth);
    return out;
  };
  MoveOutcome death = runDeath(constant);
  check(!death.wasBirth, "the zero-weight death arm takes a death step");
  check(death.alpha == expected,
        "a death of zero-weight leaves accepts on prior x transition alone");
  check(runDeath(linear).alpha == expected,
        "and does not read the leaf model either");

  // the change move: the single available rule is the current one, so the
  // subtree prior and the proposal correction both cancel and the acceptance
  // is the likelihood ratio by itself
  ext_rng_setSeed(rng, 20260821u);
  buildSplit(zeros.data());
  MoveContext changeCtx{store,        growPrior, 0.0, 0.0, 0.0, 0.0, 0.0,
                        zeros.data(), k,         scratch};
  bool changeTaken = false;
  double changeAlpha = changeMove(changeCtx, constant, rng, tree, tree.rows(),
                                  y.data(), sigma, &changeTaken);
  check(changeAlpha == 1.0,
        "a change move between zero-weight branches scores exactly 1");

  ext_rng_destroy(rng);
  printf("ok: a zero-weight leaf contributes nothing (birth and death alpha "
         "%.17g, change 1.0)\n",
         expected);
}

static void testLinearLeafMutation(ext_rng* rng) {
  const size_t n = 200, p = 3;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = 2.0 * runif01() - 1.0;
    x[i + 2 * n] = runif01();
    double u1 = runif01(), u2 = runif01();
    double normal = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    y[i] = (x[i] > 0.5 ? x[i + n] : 0.0) + 0.2 * normal;
  }

  SamplerOptions options;
  options.numTrees = 20;
  size_t covariates[] = {1};
  options.leafCovariateColumns = covariates;
  options.numLeafCovariates = 1;

  std::unique_ptr<SamplerBase> sampler = createSampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    1.0, 3.0, 0.37804942330213542, options, &rng);
  Results warmup;
  sampler->run(150, 0, warmup);

  // a constant split column empties a child of every tree that uses it:
  // the transaction rolls back and sampling continues
  std::vector<double> badX(x);
  for (size_t i = 0; i < n; ++i) badX[i] = 0.5;
  check(sampler->setPredictor(badX.data(), false, false) ==
          PredictorUpdateResult::rolledBack,
        "a degenerate split column rolls back");

  // jittering the leaf covariate leaves every partition intact (codes are
  // driven by the unchanged split columns' cuts only when the jitter stays
  // within bins; force-update to be deterministic) and the fits pick up the
  // regathered covariates
  std::vector<double> newX(x);
  for (size_t i = 0; i < n; ++i) newX[i + n] = x[i + n] * 1.1;
  check(sampler->setPredictor(newX.data(), true, true) ==
          PredictorUpdateResult::accepted,
        "a forced covariate update installs");

  const size_t numSamples = 100;
  std::vector<double> trainingFits(n * numSamples);
  Results results;
  results.trainingFits = trainingFits.data();
  sampler->run(50, numSamples, results);
  bool allFinite = true;
  for (double fit : trainingFits) allFinite = allFinite && std::isfinite(fit);
  check(allFinite, "fits stay finite through predictor mutation");

  // per-observation updates sweep the covariate column through the real
  // session machinery
  std::vector<double> newColumn(n);
  for (size_t i = 0; i < n; ++i) newColumn[i] = newX[i + n] + 0.01;
  std::vector<unsigned char> installedBytes(n);
  bool* installed = reinterpret_cast<bool*>(installedBytes.data());
  check(sampler->updatePredictorPerObservation(newColumn.data(), 1, installed),
        "per-observation update finalizes");

  // whole-data replacement re-standardizes and continues: the new data
  // doubles the varying slope, which the continued chain recovers
  const size_t n2 = 150;
  std::vector<double> x2(n2 * p), y2(n2), f2(n2);
  for (size_t i = 0; i < n2; ++i) {
    x2[i] = runif01();
    x2[i + n2] = 4.0 * runif01() - 2.0;
    x2[i + 2 * n2] = runif01();
    f2[i] = x2[i] > 0.5 ? 2.0 * x2[i + n2] : 0.0;
    double u1 = runif01(), u2 = runif01();
    double normal = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    y2[i] = f2[i] + 0.2 * normal;
  }
  check(sampler->setData(x2.data(), y2.data(), n2, nullptr, nullptr, nullptr,
                         0, nullptr),
        "setData ingests the replacement");

  std::vector<double> fits2(n2 * numSamples);
  Results results2;
  results2.trainingFits = fits2.data();
  sampler->run(150, numSamples, results2);

  std::vector<double> posteriorMean(n2, 0.0);
  for (size_t s = 0; s < numSamples; ++s)
    for (size_t i = 0; i < n2; ++i)
      posteriorMean[i] += fits2[i + s * n2] / (double) numSamples;
  double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0, count = 0.0;
  for (size_t i = 0; i < n2; ++i) {
    if (x2[i] <= 0.5) continue;
    sx += x2[i + n2];
    sy += posteriorMean[i];
    sxx += x2[i + n2] * x2[i + n2];
    sxy += x2[i + n2] * posteriorMean[i];
    count += 1.0;
  }
  double slope = (sxy - sx * sy / count) / (sxx - sx * sx / count);
  check(slope > 1.5 && slope < 2.5, "setData recovers the doubled slope");

  // prediction from the live trees agrees with the recorded fits
  std::vector<double> livePredictions(n2);
  sampler->predict(x2.data(), n2, 1, livePredictions.data());
  const double* lastFits = fits2.data() + (numSamples - 1) * n2;
  bool liveMatches = true;
  for (size_t i = 0; i < n2 && liveMatches; ++i)
    liveMatches = std::fabs(livePredictions[i] - lastFits[i]) < 1e-8;
  check(liveMatches, "live-tree prediction matches the last recorded fits");

  printf("ok: linear leaf mutation (post-setData slope %.2f)\n", slope);
}

// A whole-data replacement re-derives a linear leaf's covariate
// standardization, and every coefficient is restated in it: the live fit on
// rows the replacement kept is what it was, and a kept draw replays the same
// values at the same raw points. The replacement appends rows inside every
// column's range and responses inside the response's, so the cut grid, every
// route and the response transform stand and the standardization is the one
// thing that moves. Two chains, several trees, and a ring the runs have
// wrapped. Own generators and a restored runif01 stream.
static void testLinearLeafSetDataConversion() {
  std::uint64_t savedRngState = rngState;
  rngState = 161803u;
  const size_t n = 160, numAdded = 50, p = 3, numChains = 2, numTrees = 8,
    capacity = 4;
  const size_t n2 = n + numAdded;
  std::vector<double> x(n * p), y(n), x2(n2 * p), y2(n2);
  double yMin = 0.0, yMax = 0.0;
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = 2.0 * runif01() - 1.0;
    x[i + 2 * n] = 10.0 * runif01();
    y[i] = (x[i] > 0.5 ? x[i + n] : 0.0) + 0.1 * x[i + 2 * n] +
           0.2 * (runif01() - 0.5);
    yMin = i == 0 ? y[i] : std::min(yMin, y[i]);
    yMax = i == 0 ? y[i] : std::max(yMax, y[i]);
  }
  for (size_t j = 0; j < p; ++j) {
    double lo = x[j * n], hi = x[j * n];
    for (size_t i = 0; i < n; ++i) {
      x2[i + j * n2] = x[i + j * n];
      lo = std::min(lo, x[i + j * n]);
      hi = std::max(hi, x[i + j * n]);
    }
    // the appended rows crowd the top fifth of each column's range
    for (size_t i = n; i < n2; ++i)
      x2[i + j * n2] = hi - (hi - lo) * (0.01 + 0.19 * runif01());
  }
  for (size_t i = 0; i < n2; ++i)
    y2[i] = i < n ? y[i] : yMin + (yMax - yMin) * (0.05 + 0.9 * runif01());

  const size_t numTest = 30;
  std::vector<double> xTest(numTest * p);
  for (size_t i = 0; i < numTest; ++i) {
    xTest[i] = 1.4 * runif01() - 0.2;
    xTest[i + numTest] = 6.0 * runif01() - 3.0;
    xTest[i + 2 * numTest] = 30.0 * runif01() - 10.0;
  }

  std::vector<ext_rng*> rngs(numChains);
  for (size_t c = 0; c < numChains; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], 4711u + static_cast<std::uint32_t>(c));
  }
  SamplerOptions options;
  options.numTrees = numTrees;
  options.numChains = numChains;
  options.keepTrees = true;
  options.numSamplesToStore = capacity;
  size_t covariates[] = {1, 2};
  options.leafCovariateColumns = covariates;
  options.numLeafCovariates = 2;
  std::unique_ptr<SamplerBase> sampler = createSampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    1.0, 3.0, 0.37804942330213542, options, rngs.data());
  Results none;
  sampler->run(80, capacity, none);
  sampler->run(0, 2, none);  // the ring's oldest draw is no longer slot 0
  check(sampler->shape().numSavedDraws == capacity &&
          sampler->savedSlotForDraw(0) == 2,
        "setData conversion: the store is full and wrapped");

  SamplerStateData before, after;
  sampler->getState(before);
  std::vector<std::vector<double>> gridBefore(sampler->data().cutPoints);
  double anchorMin, anchorMax;
  sampler->getAnchor(anchorMin, anchorMax);
  std::vector<double> liveBefore(n * numChains), liveAfter(n2 * numChains);
  AdditiveLocation& location = *sampler->capabilities().additiveLocation;
  for (size_t c = 0; c < numChains; ++c)
    check(location.fitsWithoutOffset(c, liveBefore.data() + c * n),
          "setData conversion: live fits read");
  std::vector<double> keptBefore(numTest * capacity * numChains),
    keptAfter(keptBefore.size()), rowsBefore(n * capacity * numChains),
    rowsAfter(rowsBefore.size());
  sampler->predict(xTest.data(), numTest, 1, keptBefore.data());
  sampler->predict(x.data(), n, 1, rowsBefore.data());

  check(sampler->setData(x2.data(), y2.data(), n2, nullptr, nullptr, nullptr,
                         0, nullptr),
        "setData conversion: the replacement installs");

  sampler->getState(after);
  double newMin, newMax;
  sampler->getAnchor(newMin, newMax);
  check(sampler->data().cutPoints == gridBefore && newMin == anchorMin &&
          newMax == anchorMax,
        "setData conversion: the cut grid and the response transform stand");
  bool moved = true;
  for (size_t c = 0; c < numChains; ++c)
    for (size_t j = 0; j < 2; ++j) {
      const ForestStateData& a = before.chains[c].forests[0];
      const ForestStateData& b = after.chains[c].forests[0];
      moved = moved &&
        std::fabs(a.leafCovariateCenters[j] - b.leafCovariateCenters[j]) >
          0.05 * a.leafCovariateScales[j] &&
        a.leafCovariateScales[j] != b.leafCovariateScales[j];
    }
  check(moved, "setData conversion: both covariates' centers and scales are "
               "re-derived, on every chain");

  double worstLive = 0.0;
  for (size_t c = 0; c < numChains; ++c) {
    check(location.fitsWithoutOffset(c, liveAfter.data() + c * n2),
          "setData conversion: live fits read");
    for (size_t i = 0; i < n; ++i)
      worstLive = std::max(worstLive, std::fabs(liveAfter[i + c * n2] -
                                                liveBefore[i + c * n]));
  }
  check(worstLive < 1e-12,
        "setData conversion: the live fit on the old rows is unchanged");

  sampler->predict(xTest.data(), numTest, 1, keptAfter.data());
  sampler->predict(x.data(), n, 1, rowsAfter.data());
  double worstKept = 0.0, spread = 0.0;
  for (size_t i = 0; i < keptBefore.size(); ++i) {
    worstKept = std::max(worstKept, std::fabs(keptAfter[i] - keptBefore[i]));
    spread = std::max(spread, std::fabs(keptBefore[i] - keptBefore[0]));
  }
  for (size_t i = 0; i < rowsBefore.size(); ++i)
    worstKept = std::max(worstKept, std::fabs(rowsAfter[i] - rowsBefore[i]));
  check(spread > 1.0 && worstKept < 1e-12 * std::max(1.0, spread),
        "setData conversion: kept draws replay unchanged at new rows and at "
        "the old ones");

  std::vector<double> fits(n2 * numChains * 3);
  Results results;
  results.trainingFits = fits.data();
  sampler->run(0, 3, results);
  bool finite = true;
  for (double fit : fits) finite = finite && std::isfinite(fit);
  check(finite, "setData conversion: the chains go on drawing");

  for (ext_rng* r : rngs) ext_rng_destroy(r);
  rngState = savedRngState;
  printf("ok: linear leaf setData conversion (live %.1e, kept %.1e)\n",
         worstLive, worstKept);
}

// A live linear leaf across a setData whose covariate goes between one value
// and spread converts by the formula, a side without spread dividing by its
// placeholder 1: off a constant at 5 onto spread, then onto a constant at 7,
// each slope is multiplied by s' / s and each intercept gains
// slope (m' - m) / s. Between two constants, 7 then 9, every training row
// reads zero before and after, and the blocks stay bit for bit as built. A
// derivation over one value is refused, so each constant's center comes
// from a supplied record without spread, as a host's carried one would. No
// tree may split on that column, since a split on one value is merged and the
// blocks before and after would not pair up.
static void testLinearLeafOneSidedConversion() {
  std::uint64_t savedRngState = rngState;
  rngState = 314159u;
  const size_t n = 120, p = 3;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = 2.0 * runif01() - 1.0;
    x[i + 2 * n] = 5.0;
    y[i] = (x[i] > 0.5 ? x[i + n] : 0.0) + 0.2 * (runif01() - 0.5);
  }
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 2718u);
  SamplerOptions options;
  options.numTrees = 6;
  options.numChains = 1;
  const double splitProbabilities[] = {0.5, 0.5, 0.0};
  options.splitProbabilities = splitProbabilities;
  size_t covariates[] = {1, 2};
  options.leafCovariateColumns = covariates;
  options.numLeafCovariates = 2;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  double scales[] = {nan, nan};
  double centersAt5[] = {nan, 5.0};
  options.suppliedStandardization = SuppliedStandardization{centersAt5, scales};
  std::unique_ptr<SamplerBase> sampler = createSampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    1.0, 3.0, 0.37804942330213542, options, &rng);
  Results none;
  sampler->run(40, 0, none);

  // one setData moving column 2 to the given values, onto a constant
  // supplying its center; true where every block took the formula (or, with
  // keep, stayed bit for bit)
  auto convertsTo = [&](const std::vector<double>& column, bool keep) {
    SamplerStateData before, after;
    sampler->getState(before);
    std::vector<double> xNew(x);
    std::copy(column.begin(), column.end(), xNew.begin() + 2 * n);
    double centers[] = {nan, column[0]};
    DataReplacement replacement;
    if (std::all_of(column.begin(), column.end(),
                    [&](double v) { return v == column[0]; })) {
      replacement.standardization = DerivedValueChoice::supply;
      replacement.suppliedStandardization =
        SuppliedStandardization{centers, scales};
    }
    if (!sampler->setData(xNew.data(), y.data(), n, nullptr, nullptr,
                          nullptr, 0, nullptr, replacement))
      return false;
    sampler->getState(after);
    const ForestStateData& a = before.chains[0].forests[0];
    const ForestStateData& b = after.chains[0].forests[0];
    double m = a.leafCovariateCenters[1], mNew = b.leafCovariateCenters[1];
    double scale = std::isnan(a.leafCovariateScales[1])
      ? 1.0 : a.leafCovariateScales[1];
    double scaleNew = std::isnan(b.leafCovariateScales[1])
      ? 1.0 : b.leafCovariateScales[1];
    bool converted = m != mNew && a.trees.size() == b.trees.size();
    std::size_t numSlopes = 0, numMoved = 0;
    for (std::size_t t = 0; converted && t < a.trees.size(); ++t) {
      std::size_t leaf = 0;
      for (std::size_t k = 0; k < a.trees[t].size(); ++k) {
        if (flatKindOf(a.trees[t][k]) != FlatKind::leaf) continue;
        double slope = a.treeParams[t][2 * leaf + 1];
        double intercept = a.trees[t][k].value;
        double slopeAfter = b.treeParams[t][2 * leaf + 1];
        double interceptAfter = b.trees[t][k].value;
        if (keep) {
          converted = converted && slopeAfter == slope &&
            std::memcmp(&interceptAfter, &intercept, sizeof(double)) == 0;
        } else {
          double expected = intercept + slope * (mNew - m) / scale;
          converted = converted && slopeAfter == slope * (scaleNew / scale) &&
            std::fabs(interceptAfter - expected) <=
              1e-12 * std::max(1.0, std::fabs(expected));
        }
        ++numSlopes;
        if (slope != 0.0 && slopeAfter != slope) ++numMoved;
        ++leaf;
      }
    }
    return converted && numSlopes > 0 && (keep || numMoved > 0);
  };

  std::vector<double> spread(n), at7(n, 7.0), at9(n, 9.0);
  for (size_t i = 0; i < n; ++i) spread[i] = 5.0 + 3.0 * runif01();
  check(convertsTo(spread, false),
        "one-sided conversion: off a constant onto spread by the formula");
  sampler->run(5, 0, none);
  check(convertsTo(at7, false),
        "one-sided conversion: off spread onto a constant by the formula");
  check(convertsTo(at9, true),
        "one-sided conversion: between two constants a live block is left");

  ext_rng_destroy(rng);
  rngState = savedRngState;
  printf("ok: linear leaf one-sided setData conversion\n");
}

// leafOf must have each row where a walk of the tree's rules takes it after
// EVERY sweep of a randomized run (accepted
// and rejected moves of all kinds land across the sweeps), and again after a
// wholesale prior-drawn structure reset. A local generator and a restored
// rngState leave the shared stream untouched, so the downstream snapshot tests
// are unperturbed.
static void testLeafOfConsistency(ext_rng* /*rng*/) {
  std::uint64_t savedRngState = rngState;
  const size_t n = 200;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(localRng, 24680u);
  std::unique_ptr<ConstantLeafSampler> samplerPtr =
    makeBurnedInSampler(x, y, n, localRng);
  ConstantLeafSampler& sampler(*samplerPtr);

  const size_t numTrees = sampler.chain(0).numTrees();
  bool allMatch = true;
  auto mapsMatch = [&]() {
    for (size_t t = 0; t < numTrees && allMatch; ++t) {
      const Tree& tree = sampler.chain(0).tree(t);
      const auto leafOf = TestPeer::leafOf(sampler.chain(0), t);
      for (size_t i = 0; i < n && allMatch; ++i)
        allMatch = static_cast<int32_t>(leafOf[i]) ==
                   tree.findBottomNodeForObservation(sampler.data(), i);
    }
  };

  Results empty;
  for (int sweep = 0; sweep < 25 && allMatch; ++sweep) {
    sampler.run(1, 0, empty);
    mapsMatch();
  }
  check(allMatch, "leafOf matches a walk of each tree after every sweep");

  // the next sweep sums each tree's rows by the map before any move of it, so
  // the draw itself has to leave the map on the trees it drew
  sampler.chain(0).sampleTreesFromPrior();
  mapsMatch();
  check(allMatch, "leafOf matches a prior draw's trees as soon as it is taken");
  sampler.run(1, 0, empty);
  mapsMatch();
  check(allMatch, "leafOf matches after the sweep that follows a prior draw");

  ext_rng_destroy(localRng);
  rngState = savedRngState;
  printf("ok: leafOf consistency\n");
}

// A wholesale prior structure draw returns the forest to the zero-fit state a
// freshly built chain carries: totalFits zero, so the cached-fits evaluator
// mu[leafOf] the next sweep's residual roll reads agrees with it (INV-1), and
// every map entry indexes the reset arena (INV-2, which a draw that SHRINKS a
// tree breaks unless the map moves with the values). A local generator and a
// restored rngState leave the shared stream untouched.
static void testPriorResetContract(ext_rng* /*rng*/) {
  std::uint64_t savedRngState = rngState;
  const size_t n = 200;
  std::vector<double> x, y;
  makeMutationData(x, y, n);
  ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(localRng, 13579u);
  std::unique_ptr<ConstantLeafSampler> samplerPtr =
    makeBurnedInSampler(x, y, n, localRng);
  ConstantLeafSampler& sampler(*samplerPtr);
  const size_t numTrees = sampler.chain(0).numTrees();

  // the burn-in leaves real fits behind, so the zeroing below is a change of
  // state rather than a no-op restatement of construction
  bool anyFit = false;
  for (double v : forestTotals(sampler, 0))
    if (v != 0.0) { anyFit = true; break; }
  check(anyFit, "the burn-in left non-zero totalFits");

  sampler.chain(0).sampleTreesFromPrior();

  check(TestPeer::treesRouteTheirRows(sampler.chain(0)),
        "a prior reset leaves every row's map on its leaf");

  bool totalZero = true;
  for (double v : forestTotals(sampler, 0))
    totalZero = totalZero && v == 0.0;
  check(totalZero, "a prior reset zeroes totalFits");

  // one sweep on, totalFits sums the per-tree fits again: the roll retired
  // exactly the cached fits it read, so no displacement enters the chain. The
  // two sides are the same quantity by different summation orders (the roll's
  // running residual against a gather over mu[leafOf]), hence a last-ulp band
  // rather than equality.
  Results empty;
  sampler.run(1, 0, empty);
  std::vector<double> perTree = TestPeer::treeFits(sampler.chain(0));
  std::vector<double> total = forestTotals(sampler, 0);
  bool invariantHolds = true;
  double worstDeviation = 0.0;
  for (size_t i = 0; i < n; ++i) {
    double sum = 0.0;
    for (size_t t = 0; t < numTrees; ++t) sum += perTree[t * n + i];
    double deviation = std::fabs(sum - total[i]);
    if (deviation > worstDeviation) worstDeviation = deviation;
    invariantHolds = invariantHolds &&
      deviation <= 1.0e-12 * (1.0 + std::fabs(total[i]));
  }
  check(invariantHolds, "totalFits sums the per-tree fits after a reset sweep");

  ext_rng_destroy(localRng);

  // an arena SHRINK is the bounds half: growSubtreeFromPrior returns before its
  // Bernoulli when the growth probability is zero, so a flattened prior forces
  // bare roots and consumes no draws. Any observation whose pre-reset leaf id
  // survived would then index past the one-node arena. The check reads only
  // leafOf and nodes.size(), never mu, so it diagnoses the read without making
  // it.
  std::vector<double> xShrink, yShrink;
  makeMutationData(xShrink, yShrink, n);
  ext_rng* shrinkRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(shrinkRng, 86420u);
  std::unique_ptr<ConstantLeafSampler> shrunkPtr =
    makeBurnedInSampler(xShrink, yShrink, n, shrinkRng);
  ConstantLeafSampler& shrunk(*shrunkPtr);

  bool anyGrown = false;
  for (size_t t = 0; t < numTrees; ++t)
    anyGrown = anyGrown || shrunk.chain(0).tree(t).nodes.size() > 1;
  check(anyGrown, "the burn-in grew at least one tree");

  ModelParameters flat;
  flat.base = 0.0;
  shrunk.chain(0).setModel(flat);
  shrunk.chain(0).sampleTreesFromPrior();

  bool insideArena = true;
  for (size_t t = 0; t < numTrees; ++t) {
    const auto leafOf = TestPeer::leafOf(shrunk.chain(0), t);
    size_t arenaSize = shrunk.chain(0).tree(t).nodes.size();
    for (size_t i = 0; i < n; ++i)
      if (leafOf[i] >= arenaSize) { insideArena = false; break; }
  }
  check(insideArena, "the obs-to-leaf map stays inside the reset arena");

  ext_rng_destroy(shrinkRng);
  rngState = savedRngState;
  printf("ok: prior reset contract (INV-1 residual %.2e)\n", worstDeviation);
}

// The move-validity predicates, called directly. ruleIsValid and the two
// subtree predicates under it decide whether a swap or change proposal is
// SCORED or treated as a no-op, and they are reached only as a side condition
// of those moves: a wrong verdict moves a proposal between the two, which no
// structural check downstream can see. Both bounds of each are pinned here,
// against hand-built trees whose rules are set in place (the predicates read
// rules alone, so the stale member partition is not part of the question).
//
// Ordinal: a descendant splitting on the same variable must fall inside the
// interval its ancestors leave, INCLUSIVE at both ends - the cut one past
// either bound is the rule that would put two members of one leaf on opposite
// sides of an ancestor cut. An ordered factor's interval ends at the levels
// seen, past which a cut parts no two rows.
//
// Categorical: a rule's direction mask must be a nonempty STRICT subset of the
// categories reaching the node. Equality is the case a gauge that only tests
// containment admits, and it leaves the right child holding every reachable
// category and the left none.
static void testMoveValidityPredicates() {
  const size_t n = 200;
  std::vector<double> xOrdinal(n), xCategorical(n), y(n, 0.0);
  for (size_t i = 0; i < n; ++i) {
    xOrdinal[i] = static_cast<double>(i) / static_cast<double>(n - 1);
    xCategorical[i] = static_cast<double>(i % 4);
  }

  ColumnStore ordinalStore;
  built(ordinalStore.build(xOrdinal.data(), n, 1, 100));
  check(ordinalStore.numCuts[0] == 100, "the ordinal fixture has 100 cuts");

  RowedTree tree;
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), nullptr);
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(49);
  tree.birth(ordinalStore, 0, rule, y.data(), nullptr);
  int32_t left = tree.at(0).leftChild, right = left + 1;
  Rule childRule;
  childRule.variableIndex = 0;
  childRule.setSplitIndex(30);
  tree.birth(ordinalStore, left, childRule, y.data(), nullptr);
  childRule.setSplitIndex(70);
  tree.birth(ordinalStore, right, childRule, y.data(), nullptr);

  // the root's rule leaves [0, 48] to the left child and [50, 99] to the right
  auto ordinalValid = [&]() {
    return ordinalRuleIsValid(
      ordinalStore, tree, 0, 0, 0,
      static_cast<int32_t>(ordinalStore.numCuts[0]) - 1);
  };
  tree.at(left).rule.setSplitIndex(48);
  check(ordinalValid(), "a descendant AT its ancestor's upper bound is valid");
  tree.at(left).rule.setSplitIndex(49);
  check(!ordinalValid(), "a descendant one past it is not");
  tree.at(left).rule.setSplitIndex(30);
  tree.at(right).rule.setSplitIndex(50);
  check(ordinalValid(), "a descendant AT its ancestor's lower bound is valid");
  tree.at(right).rule.setSplitIndex(49);
  check(!ordinalValid(), "a descendant one below it is not");
  tree.at(right).rule.setSplitIndex(70);

  // and the same through the dispatcher, which reads the interval itself
  MoveScratch scratch;
  CGMTreePrior prior;
  MoveContext ordinalCtx{ordinalStore, prior, 0.5, 0.1, 0.0, 0.0, 0.5,
                         nullptr,      2.0,   scratch};
  check(ruleIsValid(ordinalCtx, tree, 0, 0),
        "ruleIsValid accepts the well-formed ordinal subtree");
  tree.at(left).rule.setSplitIndex(60);  // outside [0, 48]
  check(!ruleIsValid(ordinalCtx, tree, 0, 0),
        "ruleIsValid refuses a descendant outside its ancestor interval");

  // on an ordered factor the bounds are the levels seen, here 0, 2, 4 and 7 of
  // 8: with the root's cut between 2 and 3, those to the right start at 4
  std::vector<double> xOrdered(n);
  for (size_t i = 0; i < n; ++i)
    xOrdered[i] = std::vector<double>{0, 2, 4, 7}[i % 4];
  const ColumnKind ordered = ColumnKind::orderedFactor;
  const std::uint32_t numLevels = 8;
  ColumnStore orderedStore;
  built(orderedStore.build(xOrdered.data(), n, 1, 100, false, &ordered, nullptr,
                           0, &numLevels));
  MoveContext orderedCtx{orderedStore, prior, 0.5, 0.1, 0.0, 0.0, 0.5,
                         nullptr,      2.0,   scratch};
  auto orderedValid = [&](int32_t leftCut, int32_t rightCut) {
    tree.at(0).rule.setSplitIndex(2);
    tree.at(left).rule.setSplitIndex(leftCut);
    tree.at(right).rule.setSplitIndex(rightCut);
    return ruleIsValid(orderedCtx, tree, 0, 0);
  };
  check(orderedValid(0, 4) && orderedValid(1, 6),
        "a descendant between two levels seen on its side is valid");
  check(!orderedValid(0, 3),
        "a descendant past the levels seen on its side is not");

  ColumnKind type = ColumnKind::categorical;
  ColumnStore categoricalStore;
  PredictorSource source =
    densePredictorSource(xCategorical.data(), n, 1, &type);
  built(categoricalStore.build(source, nullptr, 100, false));
  check(categoricalStore.categoryCounts[0] == 4,
        "the categorical fixture has four levels");

  RowedTree categoricalTree;
  categoricalTree.initialize(n);
  categoricalTree.sumLeavesUnder(0, y.data(), nullptr);
  Rule categoricalRule;
  categoricalRule.variableIndex = 0;
  categoricalRule.setCategoryDirections(0x3u);
  categoricalTree.birth(categoricalStore, 0, categoricalRule, y.data(),
                        nullptr);
  std::uint64_t reachable =
    categoricalTree.reachableCategories(categoricalStore, 0, 0);
  check(reachable == 0xfu, "every category reaches the root");

  auto categoricalValid = [&](std::uint64_t directions) {
    categoricalTree.at(0).rule.setCategoryDirections(directions);
    return categoricalSubtreeIsValid(categoricalTree, 0, 0, reachable);
  };
  check(categoricalValid(0x3u),
        "a nonempty strict subset of the reachable categories is valid");
  check(!categoricalValid(0x0u), "an empty direction mask is not");
  check(!categoricalValid(reachable),
        "a mask equal to the reachable set is not: it empties the left child");
  check(!categoricalValid(0x13u),
        "a mask reaching outside the reachable set is not");

  categoricalValid(0x3u);
  MoveContext categoricalCtx{categoricalStore, prior, 0.5, 0.1, 0.0, 0.0, 0.5,
                             nullptr, 2.0, scratch};
  check(ruleIsValid(categoricalCtx, categoricalTree, 0, 0),
        "ruleIsValid accepts the well-formed categorical subtree");
  categoricalValid(reachable);
  check(!ruleIsValid(categoricalCtx, categoricalTree, 0, 0),
        "ruleIsValid refuses a rule at the reachable set");

  printf("ok: move validity predicates\n");
}

// ---------------------------------------------------------------------------
// The perturb move: a same-variable cut displacement, at most the context's
// width in grid positions (perturbWidth by default).
//
// Two claims are checked here. FIRST, the interval invariance the reverse
// window count rests on: findGoodOrdinalRules reads ancestors and descendants
// and never the node's own rule, so installing ANY in-interval cut at the node
// must leave [lo, hi] exactly where it was - which is what lets the move take
// |W(c')| on the unmodified tree instead of re-enumerating on T'. SECOND, what
// the move may change: the split VARIABLE of every node and the tree's SHAPE
// are invariant, at most one cut moves per accepted proposal, and it moves by
// at most the width. A categorical rule has no cut to displace and is never
// eligible, so an all-categorical tree is a no-op.
// ---------------------------------------------------------------------------
static void testPerturbMove() {
  const size_t n = 240, p = 2;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i) / static_cast<double>(n);
    x[i + n] = static_cast<double>((i * 7) % n) / static_cast<double>(n);
    y[i] = 2.0 * x[i] - x[i + n] + 0.01 * static_cast<double>(i % 13);
  }
  ColumnStore store;
  built(store.build(x.data(), n, p, 10u, false));
  check(store.numCuts[0] == 10 && store.numCuts[1] == 10,
        "perturb fixture: ten cuts per ordinal column");

  std::vector<double> ones(n, 1.0);
  MoveScratch scratch;
  CGMTreePrior prior;
  RowedTree tree;
  auto split = [&](int32_t node, int32_t variable, int32_t index) {
    Rule rule;
    rule.variableIndex = variable;
    rule.setSplitIndex(index);
    tree.birth(store, node, rule, y.data(), ones.data());
  };

  // ---- the interval invariance ----
  // A chain of three splits on the SAME column: the middle node carries an
  // ancestor above it and a descendant below, so its interval is pinned on
  // both sides and neither bound is the column's own.
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), ones.data());
  split(0, 0, 6);
  int32_t middle = tree.at(0).leftChild;
  split(middle, 0, 3);
  split(tree.at(middle).leftChild, 0, 1);

  MoveContext ctx{store,       prior, 0.0, 0.0, 1.0, 0.0, 0.5,
                  ones.data(), 2.0,   scratch};
  int32_t lower, upper;
  findGoodOrdinalRules(ctx, tree, middle, 0, &lower, &upper);
  check(lower == 2 && upper == 5,
        "the middle node's descendant-valid interval is [2, 5]");
  check(tree.at(middle).rule.splitIndex() >= lower &&
          tree.at(middle).rule.splitIndex() <= upper,
        "the current rule lies inside its own valid interval");

  int32_t restore = tree.at(middle).rule.splitIndex();
  bool invariant = true;
  for (int32_t j = lower; j <= upper; ++j) {
    tree.at(middle).rule.setSplitIndex(j);
    int32_t installedLower, installedUpper;
    findGoodOrdinalRules(ctx, tree, middle, 0, &installedLower,
                         &installedUpper);
    invariant &= installedLower == lower && installedUpper == upper;
  }
  tree.at(middle).rule.setSplitIndex(restore);
  check(invariant,
        "findGoodOrdinalRules returns the same pair for every in-interval rule "
        "installed at the node");

  // the window counts that invariance makes exact, at the clipped end and away
  // from it: |W(3)| is {2, 4} and |W(2)| is {3} alone
  auto windowSize = [&](int32_t c) {
    return std::min(upper, c + perturbWidth) - std::max(lower, c - perturbWidth);
  };
  check(windowSize(3) == 2 && windowSize(2) == 1 && windowSize(5) == 1,
        "the window is two positions in the interior and one at each end");

  // ---- the walk: cuts move, variables and shape do not ----
  auto shapeAndVariables = [&]() {
    std::vector<int32_t> subtree, digest;
    tree.fillSubtree(0, subtree);
    for (int32_t i : subtree) {
      digest.push_back(i);
      digest.push_back(tree.at(i).isBottom() ? -1 : tree.at(i).rule.variableIndex);
    }
    return digest;
  };
  auto cuts = [&]() {
    std::vector<int32_t> subtree, indices;
    tree.fillSubtree(0, subtree);
    for (int32_t i : subtree)
      indices.push_back(tree.at(i).isBottom() ? -1
                                             : tree.at(i).rule.splitIndex());
    return indices;
  };

  ConstantGaussianLeaf constant{0.7};
  int acceptedByWidth[2] = {0, 0}, longestByWidth[2] = {0, 0};
  // the default window, then a width of three set through the context, as
  // n.perturb.cuts sets it: no accepted move goes farther than the width, and
  // at three some go farther than one
  for (int32_t width : {perturbWidth, static_cast<int32_t>(3)}) {
    ctx.perturbWidth = width;
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), ones.data());
    split(0, 0, 5);
    split(tree.at(0).leftChild, 1, 4);
    split(tree.at(0).leftChild + 1, 0, 8);
    split(tree.at(tree.at(0).leftChild).leftChild, 1, 1);

    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 20260907u);

    std::vector<int32_t> reference = shapeAndVariables();
    int accepted = 0, moved = 0, longest = 0;
    bool structurePreserved = true, dispatchedPerturb = true;
    for (int step = 0; step < 400; ++step) {
      std::vector<int32_t> before = cuts();
      bool stepTaken = false;
      StepType stepType = StepType::change;
      // birth/death 0, swap 0, perturb 1: the dispatch's third branch is the
      // only reachable one
      metropolisJumpForTree(ctx, constant, rng, tree, tree.rows(), y.data(),
                            1.0, &stepTaken, &stepType);
      dispatchedPerturb &= stepType == StepType::perturb;
      structurePreserved &= shapeAndVariables() == reference;
      std::vector<int32_t> after = cuts();
      int changes = 0;
      for (size_t i = 0; i < after.size(); ++i) {
        if (after[i] == before[i]) continue;
        ++changes;
        int displacement = std::abs(after[i] - before[i]);
        if (displacement > longest) longest = displacement;
      }
      if (stepTaken) ++accepted;
      if (changes > 0) ++moved;
      check(changes <= 1, "a perturb proposal displaces at most one cut");
      check(changes == 0 || stepTaken,
            "a rejected perturb restores the rule it displaced");
    }
    ext_rng_destroy(rng);

    check(dispatchedPerturb,
          "the dispatch reaches perturbMove at a perturb probability of one");
    check(structurePreserved,
          "no perturb changes a split variable or the tree's shape");
    check(moved > 0, "the walk actually displaces cuts");
    check(moved == accepted, "every displacement left standing was accepted");
    check(longest > 0 && longest <= width,
          "no accepted perturb moves a cut by more than the width");
    check(width == 1 || longest > 1, "a wider window moves a cut farther");
    acceptedByWidth[width == 1 ? 0 : 1] = accepted;
    longestByWidth[width == 1 ? 0 : 1] = longest;
  }
  ctx.perturbWidth = perturbWidth;

  // ---- a categorical rule has no cut, so it is never eligible ----
  ColumnKind type = ColumnKind::categorical;
  std::vector<double> xCategorical(n);
  for (size_t i = 0; i < n; ++i)
    xCategorical[i] = static_cast<double>(i % 4);
  ColumnStore categoricalStore;
  PredictorSource source =
    densePredictorSource(xCategorical.data(), n, 1, &type);
  built(categoricalStore.build(source, nullptr, 100, false));

  RowedTree categoricalTree;
  categoricalTree.initialize(n);
  categoricalTree.sumLeavesUnder(0, y.data(), ones.data());
  Rule categoricalRule;
  categoricalRule.variableIndex = 0;
  categoricalRule.setCategoryDirections(0x3u);
  categoricalTree.birth(categoricalStore, 0, categoricalRule, y.data(),
                        ones.data());
  MoveContext categoricalCtx{categoricalStore, prior,       0.0, 0.0, 1.0,
                             0.0,              0.5,         ones.data(), 2.0,
                             scratch};
  ext_rng* categoricalRng =
    ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(categoricalRng, 20260908u);
  bool categoricalStepTaken = true;
  double categoricalAlpha =
    perturbMove(categoricalCtx, constant, categoricalRng, categoricalTree,
                categoricalTree.rows(), y.data(), 1.0, &categoricalStepTaken);
  ext_rng_destroy(categoricalRng);
  check(categoricalAlpha == -1.0 && !categoricalStepTaken,
        "an all-categorical tree offers perturb no eligible node");

  printf("ok: perturb move (interval invariance over %d installed rules, "
         "accepted of 400 at widths 1 and 3: %d and %d, longest displacement "
         "%d and %d)\n",
         upper - lower + 1, acceptedByWidth[0], acceptedByWidth[1],
         longestByWidth[0], longestByWidth[1]);
}


// ---------------------------------------------------------------------------
// The rule-Gibbs move: an exact draw of the split rule at a nog node.
//
// Four claims. FIRST, the neighborhood identity: the kernel's own log weights
// must agree, candidate for candidate, with a reference assembly that installs
// each rule, refreshes the subtree and reads CGMTreePrior and
// logLikelihoodForBranch directly - the same score the acceptance would have
// compared, and no candidate that score refuses. SECOND, emptiness is
// membership: under a weight vector that leaves one side of a cut no weight,
// the candidate set does not move and that candidate scores its weighted
// side's marginal alone. THIRD, closure: the enumeration reads ancestors
// only, so installing any candidate at the node leaves the candidate set where
// it was, which is what lets the draw skip a reverse count. FOURTH, the draw
// itself: at a one-split tree the conditional is fixed and enumerable, so the
// realized frequencies over a long walk must match it.
//
// Under the private BARTCORE_RULE_GIBBS_CUT_ONLY build every claim is made of
// the RESTRICTED set instead - the incumbent variable's cuts alone - which is
// the reference assembly over those candidates, closure read from another cut
// of the same variable, and the same enumerated conditional at four states
// rather than eight. A fifth claim is the variant's own: the split variable
// never moves through the kernel, so a rule_gibbs-dominant walk leaves it
// where it was and only change can take it elsewhere.
// ---------------------------------------------------------------------------
static void testRuleGibbsMove() {
  const size_t n = 240, p = 2;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % 8) / 8.0;
    x[i + n] = static_cast<double>((i / 8) % 8) / 8.0;
    y[i] = 0.3 * x[i] - 0.25 * x[i + n] + 0.05 * static_cast<double>(i % 5);
  }
  ColumnStore store;
  built(store.build(x.data(), n, p, 4u, false));
  check(store.numCuts[0] == 4 && store.numCuts[1] == 4,
        "rule_gibbs fixture: four cuts per ordinal column");

  std::vector<double> ones(n, 1.0);
  MoveScratch scratch;
  CGMTreePrior prior;
  ConstantGaussianLeaf constant{0.7};
  RowedTree tree;
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), ones.data());
  Rule rootRule;
  rootRule.variableIndex = 0;
  rootRule.setSplitIndex(1);
  tree.birth(store, 0, rootRule, y.data(), ones.data());
  check(tree.childrenAreBottom(0), "the fixture's root is a nog node");

  MoveContext ctx{store,       prior, 0.0, 0.0, 0.0, 1.0, 0.5,
                  ones.data(), 2.0,   scratch};
  const double sigma = 1.0;

  // the reference assembly, candidate by candidate: the node's own prior
  // factors, the prior strictly below it and the branch's score, read off the
  // tree with the candidate installed
  auto reference = [&](const MoveContext& context, bool* anyEmpty) {
    std::vector<double> out;
    int32_t leftChild = tree.at(0).leftChild;
    Rule incumbent = tree.at(0).rule;
    Tree::SubtreeSnapshot snapshot;
    for (const NogRuleCandidate& candidate : scratch.candidates) {
      tree.snapshotSubtree(0, snapshot);
      Rule rule;
      rule.variableIndex = candidate.variableIndex;
      rule.setSplitIndex(candidate.splitIndex);
      if (candidate.missingDirection >= 0)
        rule.setMissingGoesRight(candidate.missingDirection == 1);
      tree.at(0).rule = rule;
      tree.refresh(store, y.data(), context.weights);
      BranchScore score = logLikelihoodForBranch(
        context, constant, tree, 0, tree.rowsAt(0), y.data(), sigma);
      out.push_back(prior.splitVariableLogProbability(tree, store, 0) +
                    prior.ruleForVariableLogProbability(tree, store, 0) +
                    prior.treeLogProbability(tree, store, leftChild) +
                    prior.treeLogProbability(tree, store, leftChild + 1) +
                    score.logLikelihood);
      if (anyEmpty != nullptr) *anyEmpty |= score.empty;
      tree.restoreSubtree(snapshot);
      tree.at(0).rule = incumbent;
      tree.place(store);
    }
    return out;
  };

  // normalized over the candidates, which is what the draw runs over
  auto normalize = [&](const std::vector<double>& logWeight) {
    std::vector<double> out(logWeight.size(), 0.0);
    double largest = -HUGE_VAL, total = 0.0;
    for (size_t i = 0; i < logWeight.size(); ++i)
      if (logWeight[i] > largest) largest = logWeight[i];
    for (size_t i = 0; i < logWeight.size(); ++i)
      total += std::exp(logWeight[i] - largest);
    for (size_t i = 0; i < logWeight.size(); ++i)
      out[i] = std::exp(logWeight[i] - largest) / total;
    return out;
  };

  // ---- the neighborhood identity ----
  check(enumerateNogRuleNeighborhood(ctx, constant, tree, 0,
                                     tree.rowsUnder(0).data(), y.data(), sigma),
        "the enumeration finds candidates");
#ifdef BARTCORE_RULE_GIBBS_CUT_ONLY
  // the cut-only build holds the incumbent variable, so the set is x1's four
  // cuts and every claim below reads on those
  check(scratch.candidates.size() == 4,
        "the cut-only enumeration is the incumbent variable's cuts alone");
  bool onIncumbentVariable = true;
  for (const NogRuleCandidate& candidate : scratch.candidates)
    onIncumbentVariable &= candidate.variableIndex == rootRule.variableIndex;
  check(onIncumbentVariable,
        "no cut-only candidate leaves the incumbent variable");
#else
  check(scratch.candidates.size() == 8,
        "two variables at four cuts each, none of them occupancy-empty");
#endif

  bool referenceEmpty = false;
  std::vector<double> referenceWeight = reference(ctx, &referenceEmpty);
  std::vector<double> kernelWeight;
  for (const NogRuleCandidate& candidate : scratch.candidates)
    kernelWeight.push_back(candidate.logWeight);
  std::vector<double> kernelProbability = normalize(kernelWeight);
  std::vector<double> referenceProbability = normalize(referenceWeight);
  double worstIdentity = 0.0;
  for (size_t i = 0; i < kernelWeight.size(); ++i) {
    double gap =
      std::fabs(kernelProbability[i] - referenceProbability[i]);
    if (gap > worstIdentity) worstIdentity = gap;
  }
  check(!referenceEmpty,
        "no candidate is a rule logLikelihoodForBranch would refuse");
  check(worstIdentity < 1e-12,
        "the kernel's normalized weights are the reference assembly's");

  // ---- closure: the candidate set does not read the node's own rule ----
  std::vector<NogRuleCandidate> fromIncumbent(scratch.candidates);
  Rule other;
#ifdef BARTCORE_RULE_GIBBS_CUT_ONLY
  // the restricted set is a deterministic function of state the move cannot
  // change, so the state it is read from is another cut of the same variable
  other.variableIndex = 0;
  other.setSplitIndex(3);
#else
  other.variableIndex = 1;
  other.setSplitIndex(2);
#endif
  tree.at(0).rule = other;
  tree.refresh(store, y.data(), ctx.weights);
  enumerateNogRuleNeighborhood(ctx, constant, tree, 0, tree.rowsUnder(0).data(),
                               y.data(), sigma);
  bool sameSet = fromIncumbent.size() == scratch.candidates.size();
  double worstWeightGap = 0.0;
  for (size_t i = 0; sameSet && i < fromIncumbent.size(); ++i) {
    sameSet &= fromIncumbent[i].variableIndex ==
                 scratch.candidates[i].variableIndex &&
               fromIncumbent[i].splitIndex == scratch.candidates[i].splitIndex;
    double gap = std::fabs(fromIncumbent[i].logWeight -
                           scratch.candidates[i].logWeight);
    if (gap > worstWeightGap) worstWeightGap = gap;
  }
  check(sameSet && worstWeightGap < 1e-9,
        "the neighborhood is the same from every state in it");
  tree.at(0).rule = rootRule;
  tree.refresh(store, y.data(), ctx.weights);

  // ---- emptiness is membership: weights never move the candidate set ----
  // zeroing every member of the first bin leaves the cut at index 0 a left
  // side holding members but no weight: still a candidate, and its right
  // side's marginal is the branch's whole score
  std::vector<double> masked(ones);
  for (size_t i = 0; i < n; ++i)
    if (store.codeAt(0, i) == 0) masked[i] = 0.0;
  MoveContext maskedCtx{store,         prior, 0.0, 0.0, 0.0, 1.0, 0.5,
                        masked.data(), 2.0,   scratch};
  tree.refresh(store, y.data(), maskedCtx.weights);
  check(enumerateNogRuleNeighborhood(maskedCtx, constant, tree, 0,
                                     tree.rowsUnder(0).data(), y.data(), sigma),
        "the enumeration finds candidates under the weights");
  bool sameUnderWeights = scratch.candidates.size() == fromIncumbent.size();
  for (size_t i = 0; sameUnderWeights && i < fromIncumbent.size(); ++i)
    sameUnderWeights &=
      fromIncumbent[i].variableIndex == scratch.candidates[i].variableIndex &&
      fromIncumbent[i].splitIndex == scratch.candidates[i].splitIndex;
  check(sameUnderWeights,
        "the candidate set under the weights is the unweighted one");
  bool maskedEmpty = false;
  std::vector<double> maskedReference = reference(maskedCtx, &maskedEmpty);
  double worstMaskedGap = 0.0;
  for (size_t i = 0; i < scratch.candidates.size(); ++i) {
    double gap = std::fabs((maskedReference[i] - maskedReference[0]) -
                           (scratch.candidates[i].logWeight -
                            scratch.candidates[0].logWeight));
    if (gap > worstMaskedGap) worstMaskedGap = gap;
  }
  check(!maskedEmpty,
        "a side of only zero-weight members is no empty leaf to the branch "
        "score either");
  check(worstMaskedGap < 1e-12,
        "and the candidate isolating it scores its weighted side's marginal");
  tree.refresh(store, y.data(), ctx.weights);

  // ---- the draw: a fixed conditional, and the frequencies that match it ----
  // the tree keeps its shape and its member set, so the conditional does not
  // move between steps and the walk is an iid sample from it
  enumerateNogRuleNeighborhood(ctx, constant, tree, 0, tree.rowsUnder(0).data(),
                               y.data(), sigma);
  std::vector<double> expected = normalize(reference(ctx, nullptr));
  std::vector<NogRuleCandidate> states(scratch.candidates);

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20260907u);
  const int numSteps = 16000;
  std::vector<int> counts(states.size(), 0);
  bool dispatchedGibbs = true, shapePreserved = true, alwaysAccepts = true;
  bool variableHeld = true;
  for (int step = 0; step < numSteps; ++step) {
    bool stepTaken = false;
    StepType stepType = StepType::change;
    double alpha =
      metropolisJumpForTree(ctx, constant, rng, tree, tree.rows(), y.data(),
                            sigma, &stepTaken, &stepType);
    dispatchedGibbs &= stepType == StepType::ruleGibbs;
    alwaysAccepts &= alpha == 1.0 && stepTaken;
    shapePreserved &= tree.childrenAreBottom(0);
    const Rule& settled(tree.at(0).rule);
    variableHeld &= settled.variableIndex == rootRule.variableIndex;
    for (size_t i = 0; i < states.size(); ++i)
      if (states[i].variableIndex == settled.variableIndex &&
          states[i].splitIndex == settled.splitIndex())
        ++counts[i];
  }
  ext_rng_destroy(rng);
  check(dispatchedGibbs,
        "the dispatch reaches ruleGibbsMove at a rule_gibbs probability of one");
  check(alwaysAccepts, "the draw is exact: every step is taken at alpha 1");
  check(shapePreserved, "the draw preserves the node's shape");

  double chiSquare = 0.0;
  int drawn = 0;
  for (size_t i = 0; i < states.size(); ++i) {
    double expectedCount = expected[i] * static_cast<double>(numSteps);
    double residual = static_cast<double>(counts[i]) - expectedCount;
    chiSquare += residual * residual / expectedCount;
    drawn += counts[i] > 0 ? 1 : 0;
  }
  // 7 degrees of freedom at alpha = 1e-5. The fixture's signal is weak on
  // purpose, so every state carries at least a tenth of the mass and no cell
  // is pooled; the conditional still spreads 0.107 to 0.143, and the same
  // counts scored against a uniform draw sit near 170, so the cell has power
  // over the weights it is asserting
  check(drawn == static_cast<int>(states.size()),
        "the walk visits every candidate the conditional gives mass");
#ifdef BARTCORE_RULE_GIBBS_CUT_ONLY
  // the same test restated for the restricted kernel: four states, so 3
  // degrees of freedom at alpha = 1e-5, against a conditional that is the
  // joint one renormalized over the incumbent variable's cuts
  check(variableHeld,
        "the cut-only kernel never moves the node's split variable");
  check(chiSquare < 25.902,
        "the realized frequencies match the restricted conditional");
#else
  (void)variableHeld;
  check(chiSquare < 35.259,
        "the realized frequencies match the enumerated conditional");
#endif

  // ---- an all-categorical design offers no eligible node, and draws ----
  ColumnKind type = ColumnKind::categorical;
  std::vector<double> xCategorical(n);
  for (size_t i = 0; i < n; ++i)
    xCategorical[i] = static_cast<double>(i % 4);
  ColumnStore categoricalStore;
  PredictorSource source =
    densePredictorSource(xCategorical.data(), n, 1, &type);
  built(categoricalStore.build(source, nullptr, 100, false));

  RowedTree categoricalTree;
  categoricalTree.initialize(n);
  categoricalTree.sumLeavesUnder(0, y.data(), ones.data());
  Rule categoricalRule;
  categoricalRule.variableIndex = 0;
  categoricalRule.setCategoryDirections(0x3u);
  categoricalTree.birth(categoricalStore, 0, categoricalRule, y.data(),
                        ones.data());
  MoveContext categoricalCtx{categoricalStore, prior, 0.0, 0.0, 0.0, 1.0, 0.5,
                             ones.data(),      2.0,   scratch};
  ext_rng* categoricalRng =
    ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(categoricalRng, 20260908u);
  bool categoricalStepTaken = true;
  double categoricalAlpha = ruleGibbsMove(
    categoricalCtx, constant, categoricalRng, categoricalTree,
    categoricalTree.rows(), y.data(), sigma, &categoricalStepTaken);
  double afterNoop = ext_rng_simulateContinuousUniform(categoricalRng);
  ext_rng_destroy(categoricalRng);
  ext_rng* freshRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(freshRng, 20260908u);
  double untouched = ext_rng_simulateContinuousUniform(freshRng);
  ext_rng_destroy(freshRng);
  check(categoricalAlpha == -1.0 && !categoricalStepTaken,
        "an all-categorical tree offers rule_gibbs no eligible node");
  check(afterNoop == untouched, "the no-op consumes no draw");
  // the monotone leaf scores against the leaf-parameter vector rather than
  // integrating, so it may not run this move
  static_assert(CutScanLeafModel<MonotoneConstantGaussianLeaf> &&
                  ParamScoringLeafModel<MonotoneConstantGaussianLeaf>,
                "the monotone leaf is excluded on the scoring conjunct, not "
                "the scan predicate");

  printf("ok: rule_gibbs move (%d candidates, identity %.2e, chi-square %.2f "
         "over %d draws)\n",
         static_cast<int>(states.size()), worstIdentity, chiSquare, numSteps);
}

/// The node rule_gibbs is tried at on the leaves that are not the constant one:
/// the left child of a split on a factor, over a numeric column with missing
/// values, one of six values and three more, the first of which splits it at
/// first and has last cuts that leave none of the node's rows on the right.
struct RuleGibbsFixture {
  static constexpr size_t n = 600, p = 6;
  std::vector<double> x = std::vector<double>(n * p);
  ColumnStore store;
  std::vector<double> residuals;
  std::vector<double> weights, counts;  // uneven, some counts 0
  std::vector<double> none = std::vector<double>(n, 0.0);
  /// Those of a linear leaf: the first few of these.
  static constexpr size_t covariates[] = {2, 0, 1, 4, 5};

  RuleGibbsFixture() : residuals(n), weights(n), counts(n) {
    const uint64_t savedRngState = rngState;
    rngState = 20270102u;
    for (size_t i = 0; i < n; ++i) {
      x[i] = i % 9 == 0 ? std::nan("") : runif01();
      x[i + n] = std::floor(6.0 * runif01());
      x[i + 3 * n] = std::floor(4.0 * runif01());
      x[i + 2 * n] = (x[i + 3 * n] < 2.0 ? 0.8 : 1.0) * runif01();
      x[i + 4 * n] = runif01();
      x[i + 5 * n] = runif01();
      // the noise level and the slope in the third column change with the second
      const bool isHigh = x[i + n] > 2.0;
      residuals[i] = (isHigh ? 0.21 : 0.18) * (2.0 * runif01() - 1.0) +
                     (isHigh ? 0.10 : 0.04) * x[i + 2 * n];
      weights[i] = 0.3 + runif01();
      counts[i] = std::floor(4.0 * runif01());
    }
    rngState = savedRngState;
    const ColumnKind kinds[] = {ColumnKind::numeric, ColumnKind::numeric,
                                ColumnKind::numeric, ColumnKind::categorical,
                                ColumnKind::numeric, ColumnKind::numeric};
    built(store.build(x.data(), n, p, 12u, false, kinds, covariates, 5));
  }

  /// \p given with the rows out that have the least value of the second column,
  /// so that a cut there leaves one child no counted row.
  std::vector<double> masked(const std::vector<double>& given) const {
    std::vector<double> result(given);
    for (size_t i = 0; i < n; ++i)
      if (store.codeAt(1, i) == 0) result[i] = 0.0;
    return result;
  }

  /// Makes \p tree the two splits and returns the lower one.
  int32_t plant(RowedTree& tree, const double* y, const double* w) const {
    Rule top, below;
    top.variableIndex = 3;
    top.setCategoryDirections(0xcu);
    below.variableIndex = 2;
    below.setSplitIndex(5);
    tree.initialize(n);
    tree.sumLeavesUnder(0, y, w);
    tree.birth(store, 0, top, y, w);
    const int32_t node = tree.at(0).leftChild;
    tree.birth(store, node, below, y, w);
    return node;
  }
};

static Rule ruleOf(const NogRuleCandidate& candidate) {
  Rule rule;
  rule.variableIndex = candidate.variableIndex;
  rule.setSplitIndex(candidate.splitIndex);
  if (candidate.missingDirection >= 0)
    rule.setMissingGoesRight(candidate.missingDirection == 1);
  return rule;
}

/// The log weight of each rule \p candidates lists at \p node, from the tree
/// with that rule in it: the prior of the node and of its children and the score
/// of the branch.
template <typename L>
static std::vector<double> logWeightsInstalled(
  const MoveContext& ctx, const L& leaf, RowedTree& tree, int32_t node,
  const double* y, double sigma,
  const std::vector<NogRuleCandidate>& candidates) {
  const Rule held = tree.at(node).rule;
  const int32_t child = tree.at(node).leftChild;
  std::vector<double> result;
  for (const NogRuleCandidate& candidate : candidates) {
    tree.at(node).rule = ruleOf(candidate);
    tree.refresh(ctx.data, y, ctx.weights);
    const BranchScore score = logLikelihoodForBranch(
      ctx, leaf, tree, node, tree.rowsAt(node), y, sigma);
    check(!score.empty, "no rule_gibbs candidate leaves a child empty");
    // one that names no direction stands for both
    const bool isBoth = candidate.missingDirection < 0 &&
                        ctx.data.hasMissing[candidate.variableIndex];
    const CGMTreePrior& prior = ctx.treePrior;
    result.push_back(
      score.logLikelihood +
      prior.splitVariableLogProbability(tree, ctx.data, node) +
      prior.ruleForVariableLogProbability(tree, ctx.data, node) +
      (isBoth ? std::log(2.0) : 0.0) +
      prior.treeLogProbability(tree, ctx.data, child) +
      prior.treeLogProbability(tree, ctx.data, child + 1));
  }
  tree.at(node).rule = held;
  tree.refresh(ctx.data, y, ctx.weights);
  return result;
}

/// Holds rule_gibbs on \p leaf to the tree as it is scored with each rule in it:
/// the weight of every rule, and the rules drawn in \p numDraws uses where that
/// is not 0. The sums the scan subtracts cost it at most \p tolerance.
template <typename L>
static void checkRuleGibbsOn(const char* name, const RuleGibbsFixture& fixture,
                             const L& leaf, const double* y,
                             const std::vector<double>& weights, double sigma,
                             int numDraws, double tolerance) {
  MoveScratch scratch;
  CGMTreePrior prior;
  MoveContext ctx{fixture.store,  prior, 0.0, 0.0, 0.0, 1.0, 0.5,
                  weights.data(), 2.0,   scratch};
  RowedTree tree;
  const int32_t node = fixture.plant(tree, y, weights.data());

  check(enumerateNogRuleNeighborhood(ctx, leaf, tree, node,
                                     tree.rowsUnder(node).data(), y, sigma),
        "rule_gibbs finds rules to draw from");
  const std::vector<NogRuleCandidate> candidates(scratch.candidates);
  if (candidates.empty()) return;
  check(std::any_of(candidates.begin(), candidates.end(),
                    [](const NogRuleCandidate& candidate) {
                      return candidate.missingDirection >= 0;
                    }),
        "the node holds rows with a missing value");
  const std::vector<index_t> rows = tree.rowsUnder(node);
  check(std::all_of(rows.begin(), rows.end(),
                    [&](index_t i) {
                      return fixture.store.codeAt(2, i) + 1u <
                             fixture.store.numCuts[2];
                    }),
        "the node has cuts that leave a child empty");
  const std::vector<double> expected =
    logWeightsInstalled(ctx, leaf, tree, node, y, sigma, candidates);
  double worst = 0.0;
  bool isWithin = true;  // a NaN is not, which worst passes over
  for (size_t i = 0; i < candidates.size(); ++i) {
    const double difference =
      std::fabs((candidates[i].logWeight - candidates[0].logWeight) -
                (expected[i] - expected[0]));
    isWithin &= difference < tolerance;
    worst = std::max(worst, difference);
  }
  check(isWithin, "a rule's weight is the tree's with that rule in it");

  double pValue = 1.0;
  size_t numCells = 0;
  if (numDraws > 0) {
    const std::vector<double> probabilities = normalizedFromLogWeights(expected);
    std::vector<double> drawn(candidates.size(), 0.0);
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 20270102u);
    bool isTaken = true;
    for (int draw = 0; draw < numDraws; ++draw) {
      bool stepTaken = false;
      isTaken &= ruleGibbsMove(ctx, leaf, rng, tree, tree.rows(), y, sigma,
                               &stepTaken) == 1.0 &&
                 stepTaken;
      const Rule& rule(tree.at(node).rule);
      for (size_t i = 0; i < candidates.size(); ++i)
        drawn[i] += candidates[i].variableIndex == rule.variableIndex &&
                    candidates[i].splitIndex == rule.splitIndex() &&
                    (candidates[i].missingDirection < 0 ||
                     (candidates[i].missingDirection == 1) ==
                       rule.missingGoesRight());
    }
    ext_rng_destroy(rng);
    check(isTaken, "every draw of a rule is taken");

    const std::vector<std::int32_t> moved = tree.leafOfRows();
    const double score =
      logLikelihoodForBranch(ctx, leaf, tree, node, tree.rowsAt(node), y, sigma)
        .logLikelihood;
    tree.refresh(fixture.store, y, weights.data());
    check(moved == tree.leafOfRows() &&
            score == logLikelihoodForBranch(ctx, leaf, tree, node,
                                            tree.rowsAt(node), y, sigma)
                       .logLikelihood,
          "the rows and their sums are where the drawn rule sends them");

    // rules too rare to count by themselves are one cell
    std::vector<double> cells(1, 0.0), shares(1, 0.0);
    for (size_t i = 0; i < candidates.size(); ++i) {
      const bool isRare = probabilities[i] * numDraws < 10.0;
      if (!isRare) {
        cells.push_back(0.0);
        shares.push_back(0.0);
      }
      (isRare ? cells.front() : cells.back()) += drawn[i];
      (isRare ? shares.front() : shares.back()) += probabilities[i];
    }
    if (shares.front() * numDraws < 10.0) {
      cells[1] += cells.front();
      shares[1] += shares.front();
      cells.erase(cells.begin());
      shares.erase(shares.begin());
    }
    numCells = cells.size();
    check(numCells > 5, "several rules are drawn often enough to count");
    pValue = chiSquareUpperTail(chiSquareStatistic(cells, shares, numDraws),
                                static_cast<double>(numCells - 1));
    check(pValue > 1e-5, "rules are drawn in proportion to their weights");
  }
  printf("ok: rule_gibbs on %s (%zu rules, within %.1e, p %.2f of %d draws in "
         "%zu cells)\n",
         name, candidates.size(), worst, pValue, numDraws, numCells);
}

/// checkRuleGibbsOn() with every row counted, with a child that has no counted
/// row, and with none counted at all, where a leaf's score is 0 and not what
/// its formula leaves of it. Each takes a copy of \p leaf, which may hold sums
/// under the weights it is used with.
template <typename L>
static void checkRuleGibbsUnderMasks(const char* name,
                                     const RuleGibbsFixture& fixture,
                                     const L& leaf, const double* y,
                                     const std::vector<double>& weights,
                                     double sigma) {
  checkRuleGibbsOn(name, fixture, L(leaf), y, weights, sigma, 20000, 1e-10);
  checkRuleGibbsOn(name, fixture, L(leaf), y, fixture.masked(weights), sigma,
                   20000, 1e-10);
  checkRuleGibbsOn(name, fixture, L(leaf), y, fixture.none, sigma, 0, 1e-10);
}

static void testRuleGibbsOnVarianceLeaves() {
  const RuleGibbsFixture fixture;
  std::vector<double> squares(fixture.residuals);
  for (double& value : squares) value *= value / 0.016;
  ConstantVarianceLeaf leaf;
  leaf.degreesOfFreedom = 17.0;
  leaf.scale = 0.9;
  checkRuleGibbsUnderMasks("variance leaves", fixture, leaf, squares.data(),
                           fixture.counts, 1.0);
}

/// The leaf with the first \p q covariates of \p fixture.
static LinearGaussianLeaf linearLeafOf(const RuleGibbsFixture& fixture,
                                       size_t q) {
  LinearGaussianLeaf leaf;
  leaf.scale = 0.1;
  leaf.initialize(fixture.store, fixture.covariates, q);
  return leaf;
}

static void testRuleGibbsOnLinearLeaves() {
  const RuleGibbsFixture fixture;
  // 2 and 5 covariates are summed by loops of other kinds
  for (size_t q : {size_t{1}, size_t{2}, size_t{5}}) {
    char name[32];
    std::snprintf(name, sizeof(name), "linear leaves, q = %zu", q);
    checkRuleGibbsUnderMasks(name, fixture, linearLeafOf(fixture, q),
                             fixture.residuals.data(), fixture.weights, 0.12);
  }
  // an infinite k: every leaf scores 0, and the rules follow their prior
  LinearGaussianLeaf pinned = linearLeafOf(fixture, 1);
  pinned.scale = 0.0;
  checkRuleGibbsOn("linear leaves pinned at 0", fixture, pinned,
                   fixture.residuals.data(), fixture.weights, 0.12, 20000,
                   1e-10);
}

/// A node of linear leaves whose ridge is too small for sums keeps its rule,
/// whichever it is: a cut near the middle has sides that would pass by
/// themselves, and a rule that could be left and not be drawn would be lost.
static void testRuleGibbsBelowTheSums() {
  const RuleGibbsFixture fixture;
  LinearGaussianLeaf leaf = linearLeafOf(fixture, 1);
  const double k = 2.0, sigma = 0.12;
  MoveScratch scratch;
  CGMTreePrior prior;
  MoveContext ctx{fixture.store, prior, 0.0, 0.0, 0.0, 1.0, 0.5, nullptr, k,
                  scratch};
  RowedTree tree;
  const double* const y = fixture.residuals.data();
  const int32_t node = fixture.plant(tree, y, nullptr);
  const int32_t child = tree.at(node).leftChild;

  // the largest diagonal entry of U'U over a node's rows
  const size_t covariate = fixture.covariates[0];
  auto largestSquare = [&](int32_t of) {
    double sum = 0.0;
    const std::vector<index_t> rows = tree.rowsUnder(of);
    for (index_t i : rows) {
      const double u = (fixture.x[i + covariate * fixture.n] -
                        leaf.covariateMeans()[0]) /
                       leaf.covariateSds()[0];
      sum += u * u;
    }
    return std::max(sum, static_cast<double>(rows.size()));
  };
  const double ofAll = largestSquare(node);
  auto setRelativeRidge = [&](double theta) {
    leaf.scale = k * sigma / std::sqrt(theta * ofAll);
  };
  auto hasCandidates = [&] {
    return enumerateNogRuleNeighborhood(ctx, leaf, tree, node,
                                        tree.rowsUnder(node).data(), y, sigma);
  };

  setRelativeRidge(1.1e-9);
  check(hasCandidates(), "a node just above the limit has rules to draw from");
  const std::vector<NogRuleCandidate> candidates(scratch.candidates);

  setRelativeRidge(0.95e-9);
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20270102u);
  bool isKept = true, sidesPass = false;
  for (const NogRuleCandidate& candidate : candidates) {
    const Rule rule = ruleOf(candidate);
    tree.at(node).rule = rule;
    tree.refresh(fixture.store, y, nullptr);
    sidesPass |= largestSquare(child) < 0.94 * ofAll &&
                 largestSquare(child + 1) < 0.94 * ofAll;
    bool stepTaken = true;
    isKept &= !hasCandidates() &&
              ruleGibbsMove(ctx, leaf, rng, tree, tree.rows(), y, sigma,
                            &stepTaken) == -1.0 &&
              !stepTaken && tree.at(node).rule.equals(rule);
  }
  ext_rng_destroy(rng);
  check(sidesPass, "a cut has sides that are above the limit by themselves");
  check(isKept, "a node below the limit keeps whichever rule it holds");
  printf("ok: rule_gibbs below the limit of the sums (%zu rules kept)\n",
         candidates.size());
}

// The weighted kernels against the exact posterior. A root and its left child
// split, the shape fixed, over a column whose four values 0, 7, 9 and 10 put
// its three cuts at weights 7, 2 and 1 and a column of four equally spaced
// values that stays unweighted. Every state of the shape is enumerated and
// scored by the prior and the branch's likelihood; change alone, and change
// beside perturb, rule_gibbs or swap, must each realize that posterior. The
// heavy cut is the lowest so that each side of change's correction decides
// acceptance somewhere: with the left child on the weighted column, the
// root's valid cuts on it are the light upper ones, 3 or 1 of the interval's
// 10, so a change into such a state is accepted at 1/9 to 3/7 under the prior
// alone, and counts in place of weights (2 or 1 of 3) more than double it.
// Counts on either side of that correction, or a weight dropped from a draw
// or a ratio, fail the mixtures that run the kernel by far more than the
// test's tolerance.
static void testWeightedCutKernels() {
  const size_t n = 160;
  const double values0[] = {0.0, 7.0, 9.0, 10.0};
  std::vector<double> x(2 * n), y(n);
  std::uint64_t generator = 20261009u;
  for (size_t i = 0; i < n; ++i) {
    generator = generator * 6364136223846793005ull + 1442695040888963407ull;
    x[i] = values0[i % 4];
    x[i + n] = static_cast<double>((i / 4) % 4);
    y[i] = 0.4 * static_cast<double>((generator >> 11) & 0xffff) / 65536.0 +
           (i % 4 == 3 ? 0.15 : 0.0);
  }
  ColumnStore store;
  built(store.build(x.data(), n, 2, 100u, false));
  check(store.numCuts[0] == 3 && store.cutsWeighted(0) &&
          store.cutWeight(0, 0) == 7.0 && store.cutWeight(0, 1) == 2.0 &&
          store.cutWeight(0, 2) == 1.0 && store.numCuts[1] == 3 &&
          !store.cutsWeighted(1),
        "weighted kernels fixture: cuts weighted 7, 2, 1 and an even column");

  std::vector<double> ones(n, 1.0);
  MoveScratch scratch;
  CGMTreePrior prior;
  ConstantGaussianLeaf constant{0.7};
  RowedTree tree;
  const double sigma = 0.3;
  auto install = [&](const int32_t* state) {
    tree.initialize(n);
    tree.sumLeavesUnder(0, y.data(), ones.data());
    Rule rule;
    rule.variableIndex = state[0];
    rule.setSplitIndex(state[1]);
    tree.birth(store, 0, rule, y.data(), ones.data());
    rule.variableIndex = state[2];
    rule.setSplitIndex(state[3]);
    tree.birth(store, tree.at(0).leftChild, rule, y.data(), ones.data());
  };

  // every rule pair the shape admits, and its log posterior
  MoveContext ctx{store, prior, 0.0, 0.0, 0.0, 0.0, 0.5, ones.data(), 2.0,
                  scratch};
  std::vector<std::array<int32_t, 4>> states;
  std::vector<double> logPosterior;
  for (int32_t v = 0; v < 2; ++v)
    for (int32_t c = 0; c < 3; ++c)
      for (int32_t w = 0; w < 2; ++w)
        for (int32_t d = 0; d < (w == v ? c : 3); ++d) {
          std::array<int32_t, 4> state = {v, c, w, d};
          install(state.data());
          BranchScore score = logLikelihoodForBranch(
            ctx, constant, tree, 0, tree.rowsAt(0), y.data(), sigma);
          check(!score.empty, "no state of the shape empties a leaf");
          states.push_back(state);
          logPosterior.push_back(prior.treeLogProbability(tree, store) +
                                 score.logLikelihood);
        }
  std::vector<double> exact = normalizedFromLogWeights(logPosterior);
  auto stateOf = [&]() {
    const Rule& root(tree.at(0).rule);
    const Rule& child(tree.at(tree.at(0).leftChild).rule);
    for (size_t s = 0; s < states.size(); ++s)
      if (states[s][0] == root.variableIndex &&
          states[s][1] == root.splitIndex() &&
          states[s][2] == child.variableIndex &&
          states[s][3] == child.splitIndex())
        return s;
    return states.size();
  };

  struct Mixture {
    const char* name;
    double swap, perturb, ruleGibbs;
  };
  const Mixture mixtures[] = {{"change", 0.0, 0.0, 0.0},
                              {"perturb", 0.0, 0.7, 0.0},
                              {"rule_gibbs", 0.0, 0.0, 0.7},
                              {"swap", 0.7, 0.0, 0.0}};
  const size_t numRecords = 20000, thin = 64;
  double worst = 1.0;
  for (const Mixture& mixture : mixtures) {
    MoveContext walk{store, prior, 0.0, mixture.swap, mixture.perturb,
                     mixture.ruleGibbs, 0.5, ones.data(), 2.0, scratch};
    install(states[0].data());
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 20261009u);
    std::vector<double> counts(states.size(), 0.0);
    bool inShape = true;
    for (size_t record = 0; record < numRecords; ++record) {
      for (size_t step = 0; step < thin; ++step) {
        bool stepTaken = false;
        StepType stepType = StepType::change;
        metropolisJumpForTree(walk, constant, rng, tree, tree.rows(), y.data(),
                              sigma, &stepTaken, &stepType);
      }
      size_t s = stateOf();
      inShape &= s < states.size();
      if (s < states.size()) counts[s] += 1.0;
    }
    ext_rng_destroy(rng);
    double pValue = chiSquareUpperTail(
      chiSquareStatistic(counts, exact, static_cast<double>(numRecords)),
      static_cast<double>(states.size() - 1));
    char line[160];
    snprintf(line, sizeof line,
             "%s on a weighted column realizes the exact posterior (p %.3g)",
             mixture.name, pValue);
    check(inShape && pValue > 1e-3, line);
    if (pValue < worst) worst = pValue;
  }
  printf("ok: weighted kernels (%d states, four mixtures, smallest p %.3g)\n",
         static_cast<int>(states.size()), worst);
}

// Every leaf of every tree holds, ascending, the rows its store sends there,
// after each sweep under every kind of move and after each step that sends rows
// anew: a predictor update taken, forced and refused, a column's, the one that
// takes rows one at a time, new cut points, new data of the same length,
// another and with a sparse column, a state put back, a prior draw and a
// regrowth from the root. The leaf's sums are taken in that order, so a list
// out of it moves draws and breaks a restored sampler's match with its source.
template <typename L>
static void checkRowsStayInOrder(const char* leaf, SamplerOptions options) {
  const std::uint64_t savedRngState = rngState;
  rngState = 0x243F6A8885A308D3ull;
  const size_t n = 400;
  std::vector<double> x, y, xLonger, yLonger;
  makeMutationData(x, y, n);
  makeMutationData(xLonger, yLonger, n + 57);

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 314159);
  options.numTrees = 15;
  options.birthOrDeathProbability = 0.4;
  options.swapProbability = 0.2;
  options.changeProbability = 0.2;
  options.perturbProbability = 0.1;
  options.ruleGibbsProbability = options.monotoneDirections == nullptr &&
      ScalarLeafModel<L> ? 0.1 : 0.0;
  Sampler<L> sampler(x.data(), y.data(), n, size_t(2), nullptr, nullptr,
                     ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542,
                     options, &rng);
  Results empty;
  size_t numUnordered = 0, numDeep = 0;
  const auto sweep = [&](const char* after) {
    char what[160];
    std::snprintf(what, sizeof what, "%s leaf: rows ascend after %s", leaf,
                  after);
    check(TestPeer::treesRouteTheirRows(sampler.chain(0)), what);
    for (int s = 0; s < 40; ++s) {
      sampler.run(1, 0, empty);
      numUnordered += !TestPeer::treesRouteTheirRows(sampler.chain(0));
    }
    for (size_t t = 0; t < options.numTrees; ++t)
      numDeep += sampler.chain(0).treeInForest(0, t).nodes.size() > 3;
  };
  sweep("creation");

  // each row at another's place: every leaf keeps its number of rows, so no
  // tree can refuse
  std::vector<double> xNew(2 * n);
  for (size_t j = 0; j < 2; ++j)
    std::reverse_copy(x.begin() + j * n, x.begin() + (j + 1) * n,
                      xNew.begin() + j * n);
  check(sampler.setPredictor(xNew.data(), false, false) ==
          PredictorUpdateResult::accepted,
        "the predictors' rows reversed are taken");
  sweep("setPredictor");
  // every value on a few cells of the grid, which empties leaves
  for (size_t i = 0; i < 2 * n; ++i) xNew[i] = 0.5 + 0.001 * x[i];
  check(sampler.setPredictor(xNew.data(), false, false) ==
          PredictorUpdateResult::rolledBack,
        "a large one is refused");
  sweep("a refused setPredictor");
  (void) sampler.setPredictor(xNew.data(), true, true);
  sweep("a forced setPredictor");
  for (size_t i = 0; i < 2 * n; ++i) xNew[i] = 0.98 * x[i] + 0.02 * runif01();
  const size_t column = 1;
  (void) sampler.updatePredictor(xNew.data() + n, &column, 1, true, false);
  sweep("updatePredictor");
  if constexpr (!VectorLeafModel<L>) {
    std::unique_ptr<bool[]> flags(new bool[n]);
    (void) sampler.updatePredictorPerObservation(x.data() + n, column,
                                                 flags.get());
    sweep("updatePredictorPerObservation");
  }
  std::vector<double> cuts;
  for (int c = 1; c < 12; ++c) cuts.push_back(c / 12.0);
  const double* grids[] = {cuts.data()};
  const std::uint32_t count = static_cast<std::uint32_t>(cuts.size());
  sampler.setCutPoints(grids, &count, &column, 1, x.data());
  sweep("setCutPoints");

  SamplerStateData state;
  sampler.getState(state);
  sampler.run(5, 0, empty);
  check(sampler.setState(state, nullptr), "the state is put back");
  sweep("setState");
  check(sampler.setData(x.data(), y.data(), n, nullptr, nullptr, nullptr, 0),
        "data of the same length are taken");
  sweep("setData at the same length");
  check(sampler.setData(xLonger.data(), yLonger.data(), n + 57, nullptr,
                        nullptr, nullptr, 0),
        "longer data are taken");
  sweep("setData at another length");
  sampler.sampleTreesFromPrior();
  sweep("sampleTreesFromPrior");
  if constexpr (ScalarLeafModel<L>) {
    if (options.monotoneDirections == nullptr) {
      sampler.growFromRoot(2);
      sweep("growFromRoot");
    }
  }
  // the second column held sparse, nine rows in ten at zero
  std::vector<int> nonzeroRows;
  std::vector<double> nonzeroValues;
  for (size_t i = 0; i < n; i += 10) {
    nonzeroRows.push_back(static_cast<int>(i));
    nonzeroValues.push_back(x[i + n]);
  }
  const int pointers[] = {0, static_cast<int>(nonzeroRows.size())};
  const std::int32_t sources[] = {0, ~0};
  PredictorSource sparse;
  sparse.numRows = n;
  sparse.numColumns = 2;
  sparse.denseValues = x.data();
  sparse.cscColumnPointers = pointers;
  sparse.cscRowIndices = nonzeroRows.data();
  sparse.cscValues = nonzeroValues.data();
  sparse.columnSources = sources;
  check(sampler.setData(sparse, y.data(), nullptr, nullptr, PredictorSource(),
                        nullptr, DataReplacement()) &&
          sampler.data().train.columnIsSparse(column),
        "sparse data are taken and held sparse");
  sweep("setData with a sparse column");
  char what[160];
  std::snprintf(what, sizeof what, "%s leaf: rows ascend after every sweep",
                leaf);
  check(numUnordered == 0, what);
  check(numDeep > 0, "some trees split more than once");
  ext_rng_destroy(rng);
  rngState = savedRngState;
}

static void testRowsStayInOrder() {
  SamplerOptions constant;
  checkRowsStayInOrder<ConstantGaussianLeaf>("constant", constant);
  SamplerOptions variance;
  variance.numVarianceTrees = 5;
  checkRowsStayInOrder<ConstantGaussianLeaf>("constant and variance", variance);
  SamplerOptions monotone;
  const std::int8_t directions[] = {1, 1};
  monotone.monotoneDirections = directions;
  checkRowsStayInOrder<MonotoneConstantGaussianLeaf>("monotone", monotone);
  const size_t covariates[] = {0};
  SamplerOptions linear;
  linear.leafCovariateColumns = covariates;
  linear.numLeafCovariates = 1;
  checkRowsStayInOrder<LinearGaussianLeaf>("linear", linear);
  printf("ok: rows ascend in every leaf\n");
}

void runMovesTests(ext_rng* rng) {
  testDartUpdate(rng);
  testDartDrawFromPrior();
  testHyperparametersFromPrior();
  testLeafOfConsistency(rng);
  testPriorResetContract(rng);
  testDartSparsityRecovery(rng);
  testSetPredictorTransaction(rng);
  testSetPredictorForced(rng);
  testRowsStayInOrder();
  testDegenerateReCutRoundTrips(rng);
  testCategoricalMissingRoundTrips(rng);
  testUpdatePredictorColumns(rng);
  testPerObservationUpdate(rng);
  testJointPerObservationUpdate();
  testJointLeafCovariateRefusal();
  testPerObservationMissingCommit(rng);
  testQuantilePredictorUpdate(rng);
  testRefreshCountChange();
  testRefreshByValue();
  testSetCutPoints(rng);
  testDegenerateRootGuard();
  testMultiChainMutation();
  testLogisticMutation(rng);
  testCategoricalMutation(rng);
  testOrderedFactorMutation(rng);
  testLinearLeafMutation(rng);
  testLinearLeafSetDataConversion();
  testLinearLeafOneSidedConversion();
  testSingleScoreDropsSharedRounding(1.0);
  testSingleScoreDropsSharedRounding(0.5);
  testSingleMonotoneScoreIsBounded();
  testEmptyLeafVetoCountsMembers();
  testZeroWeightTreeKeepsMoving();
  testZeroWeightLeafContributesNothing();
  testMoveValidityPredicates();
  testPerturbMove();
  testRuleGibbsMove();
  testRuleGibbsOnVarianceLeaves();
  testRuleGibbsOnLinearLeaves();
  testRuleGibbsBelowTheSums();
  testWeightedCutKernels();
}
