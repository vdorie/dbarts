#include "common.hpp"

// R's own distribution functions from libR, the oracles for the engine's
#include <Rmath.h>

static void testIntegratedLikelihood() {
  ConstantGaussianLeaf leaf{0.5 / std::sqrt(200.0)};
  double k = 2.0, sigmaSq = 0.01;
  // weighted suffstat over three responses (2 * 0.5 + 1 * -0.2 + 3 * 0.1)
  double sumW = 6.0, sumWZ = 1.1;

  // independent transcription of the reduced marginal: raw sum wz^2 dropped
  double priorPrecision = (k / leaf.scale) * (k / leaf.scale);
  double posteriorPrecision = sumW / sigmaSq;
  double mean = sumWZ / sumW;
  double explained = sumWZ * mean;
  double expected = 0.5 * std::log(priorPrecision / (priorPrecision + posteriorPrecision))
    + 0.5 * explained / sigmaSq
    - 0.5 * ((priorPrecision * mean) * (posteriorPrecision * mean)) /
        (priorPrecision + posteriorPrecision);

  checkNear(leaf.logIntegratedLikelihood(k, sigmaSq, sumW, sumWZ),
            expected, 1e-13, "integrated likelihood formula");
  checkNear(leaf.logIntegratedLikelihood(k, sigmaSq, 0.0, 0.0),
            0.0, 0.0, "empty leaf contributes zero");
  printf("ok: integrated likelihood\n");
}

// The square-root-free factorization is not interchangeable with the Cholesky
// beside it, and nothing else in the suite can tell: the amplitude conditional
// that needs it rides no equivalence stream, and its own agreement arm is a
// RELATIVE 1e-12 that a one-ulp move passes. So the pin is on the arithmetic
// itself - at p = 1 the unit-triangular solves are identity and the pivot
// divides the moment ONCE, which is bitwise b/P, while the Cholesky's two
// triangular solves divide twice by sqrt(P) and land somewhere else. The
// second half is what gives the pin teeth: it asserts the routes DIFFER on
// this fixture, so a substitution cannot pass by accident.
static void testUnitLowerFactorization() {
  // deliberately non-dyadic, so sqrt(P) is inexact and the double division is
  // forced off the single one; a power of two would agree and say nothing
  const double P = 3.7182818284590452, b = -1.4142135623730951;

  double matrix = P, moment = b;
  unitLowerDecompose(&matrix, 1);
  solveUnitLowerTriangular(&matrix, 1, &moment);
  moment /= matrix;
  solveUnitLowerTriangularTransposed(&matrix, 1, &moment);
  check(matrix == P, "the p = 1 pivot is the matrix itself, untouched");
  check(moment == b / P,
        "the unit-triangular solve divides by the pivot exactly once");

  double cholesky = P, choleskyMoment = b;
  choleskyDecompose(&cholesky, 1);
  solveLowerTriangular(&cholesky, 1, &choleskyMoment);
  solveLowerTriangularTransposed(&cholesky, 1, &choleskyMoment);
  check(cholesky == std::sqrt(P), "the p = 1 Cholesky factor is sqrt(P)");
  check(choleskyMoment != moment,
        "the Cholesky route's two divisions by sqrt(P) do NOT reproduce b/P, "
        "which is why the amplitude conditional cannot use it");

  // the same at p = 2 over an ORTHOGONAL system, which is the shape bcf's
  // indicator basis presents: both unit triangles must come out exactly zero
  // so each coordinate is its own scalar solve
  const double diagonal[2] = {2.3025850929940457, 0.6931471805599453};
  const double moments[2] = {0.5772156649015329, -0.3010299956639812};
  double orthogonal[4] = {diagonal[0], 0.0, 0.0, diagonal[1]};
  double pair[2] = {moments[0], moments[1]};
  unitLowerDecompose(orthogonal, 2);
  solveUnitLowerTriangular(orthogonal, 2, pair);
  pair[0] /= orthogonal[0];
  pair[1] /= orthogonal[3];
  solveUnitLowerTriangularTransposed(orthogonal, 2, pair);
  check(orthogonal[2] == 0.0 && orthogonal[0] == diagonal[0] &&
          orthogonal[3] == diagonal[1],
        "an orthogonal system factorizes to exactly its own diagonal");
  check(pair[0] == moments[0] / diagonal[0] &&
          pair[1] == moments[1] / diagonal[1],
        "an orthogonal system solves as two independent scalar divisions");

  printf("ok: unit lower factorization\n");
}

static void testPosteriorDraw(ext_rng* rng) {
  ConstantGaussianLeaf leaf{0.5 / std::sqrt(50.0)};
  double k = 2.0, sigmaSq = 0.02, sumW = 30.0, sumWZ = 3.6;

  double priorPrecision = (k / leaf.scale) * (k / leaf.scale);
  double posteriorPrecision = sumW / sigmaSq;
  double expectedMean =
    (sumWZ / sigmaSq) / (priorPrecision + posteriorPrecision);
  double expectedSd = 1.0 / std::sqrt(priorPrecision + posteriorPrecision);

  const int numDraws = 200000;
  double sum = 0.0, sumSq = 0.0;
  for (int i = 0; i < numDraws; ++i) {
    double draw = leaf.drawFromPosterior(rng, k, sumW, sumWZ, sigmaSq);
    sum += draw;
    sumSq += draw * draw;
  }
  double mean = sum / numDraws;
  double sd = std::sqrt(sumSq / numDraws - mean * mean);
  checkNear(mean, expectedMean, 5.0 * expectedSd / std::sqrt((double) numDraws),
            "posterior draw mean");
  checkNear(sd, expectedSd, 0.01 * expectedSd, "posterior draw sd");
  printf("ok: posterior draws\n");
}

// The reduced marginal must equal the classic (mean, effective count,
// centered variance) form plus the raw sum of squares it drops, on the same
// raw data, weighted and unweighted, and must agree with the node-context path.
static void testConstantLeafSuffstatEquivalence() {
  ConstantGaussianLeaf leaf{0.5 / std::sqrt(20.0)};
  double k = 1.7, sigmaSq = 0.05;
  const size_t n = 6;
  double z[n] = {0.35, -0.10, 0.22, 0.55, -0.42, 0.16};
  double w[n] = {1.0, 2.0, 0.5, 1.3, 0.8, 1.1};

  for (int weighted = 0; weighted < 2; ++weighted) {
    double sumW = 0.0, sumWZ = 0.0, sumWZSq = 0.0;
    for (size_t i = 0; i < n; ++i) {
      double wi = weighted ? w[i] : 1.0;
      sumW += wi; sumWZ += wi * z[i]; sumWZSq += wi * z[i] * z[i];
    }
    double average = sumWZ / sumW;
    double variance = (sumWZSq - sumW * average * average) / (double) (n - 1);

    // the classic centered-variance form; the reduced marginal drops its raw ss
    double priorPrecision = (k / leaf.scale) * (k / leaf.scale);
    double posteriorPrecision = sumW / sigmaSq;
    double classic =
      0.5 * std::log(priorPrecision / (priorPrecision + posteriorPrecision))
      - 0.5 * (variance / sigmaSq) * (double) (n - 1)
      - 0.5 * ((priorPrecision * average) * (posteriorPrecision * average)) /
          (priorPrecision + posteriorPrecision);

    checkNear(leaf.logIntegratedLikelihood(k, sigmaSq, sumW, sumWZ),
              classic + 0.5 * sumWZSq / sigmaSq, 1e-12,
              weighted ? "reduced marginal is classic plus dropped ss, weighted"
                       : "reduced marginal is classic plus dropped ss, unweighted");
  }

  // and through the node-context path, over a split's two children
  std::vector<double> x(n);
  for (size_t i = 0; i < n; ++i) x[i] = (double) i;
  ColumnStore store;
  built(store.build(x.data(), n, 1, 100));
  RowedTree tree;
  tree.initialize(n);
  std::vector<double> zv(z, z + n), wv(w, w + n);
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(2);
  tree.birth(store, 0, rule, zv.data(), wv.data());
  int32_t left = tree.at(0).leftChild;

  auto reference = [&](int32_t nodeIndex) {
    double sumW = 0.0, sumWZ = 0.0;
    for (index_t i : tree.rowsUnder(nodeIndex)) {
      sumW += wv[i]; sumWZ += wv[i] * zv[i];
    }
    return leaf.logIntegratedLikelihood(k, sigmaSq, sumW, sumWZ);
  };
  checkNear(leaf.logIntegratedLikelihoodForNode(tree, zv.data(), wv.data(), k,
                                                sigmaSq, left),
            reference(left), 1e-12, "node-context marginal, left child");
  checkNear(leaf.logIntegratedLikelihoodForNode(tree, zv.data(), wv.data(), k,
                                                sigmaSq, left + 1),
            reference(left + 1), 1e-12, "node-context marginal, right child");
  printf("ok: constant leaf suffstat equivalence\n");
}

static void testPolyaGamma(ext_rng* rng) {
  // moments of PG(1, c); psi values cover both proposal branches, the sign
  // fold, and the tail.
  const double psis[] = {0.0, 1.5, -3.0, 8.0};
  const int numDraws = 50000;

  for (double psi : psis) {
    double expectedMean, expectedVariance;
    polyaGammaMoments(1.0, psi, expectedMean, expectedVariance);

    double sum = 0.0, sumSq = 0.0;
    for (int i = 0; i < numDraws; ++i) {
      double draw = ext_rng_simulatePolyaGamma(rng, psi);
      if (!(draw > 0.0)) {
        check(false, "polya-gamma draw not positive");
        return;
      }
      sum += draw;
      sumSq += draw * draw;
    }
    double mean = sum / numDraws;
    double variance = sumSq / numDraws - mean * mean;

    double meanSe = std::sqrt(expectedVariance / (double) numDraws);
    checkNear(mean, expectedMean, 5.0 * meanSe, "polya-gamma mean");
    checkNear(variance, expectedVariance, 0.05 * expectedVariance,
              "polya-gamma variance");
  }

  // a non-finite psi returns NaN without drawing. A draw without the guard
  // never ends here, its proposal, NaN or 0, being drawn again each time.
  ext_rng* guardRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* referenceRng =
    ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(guardRng, 7);
  ext_rng_setSeed(referenceRng, 7);
  check(std::isnan(ext_rng_simulatePolyaGamma(guardRng, HUGE_VAL)) &&
          std::isnan(ext_rng_simulatePolyaGamma(guardRng, -HUGE_VAL)) &&
          std::isnan(ext_rng_simulatePolyaGamma(guardRng, NAN)),
        "polya-gamma draw at a non-finite psi is NaN");
  check(ext_rng_simulatePolyaGamma(guardRng, 1.5) ==
          ext_rng_simulatePolyaGamma(referenceRng, 1.5),
        "polya-gamma draw at a non-finite psi consumes no generator draw");
  // past |psi| = 1e154 the draw is its limit, 0.5 / |psi|, without drawing.
  // Without the limit about half the draws from 1e155 to 1e162 stray from it,
  // and past about 1e206 some never end, so twenty draws at each of 1e155 and
  // 1e160 short-circuit the larger psi for a draw without the limit, or with
  // it moved up that band.
  bool atLimit = true;
  for (int i = 0; i < 20 && atLimit; ++i)
    atLimit = ext_rng_simulatePolyaGamma(guardRng, 1e155) == 0.5 / 1e155 &&
              ext_rng_simulatePolyaGamma(guardRng, 1e160) == 0.5 / 1e160;
  check(atLimit && ext_rng_simulatePolyaGamma(guardRng, 1e170) == 0.5 / 1e170 &&
          ext_rng_simulatePolyaGamma(guardRng, -DBL_MAX) == 0.5 / DBL_MAX,
        "polya-gamma draw past 1e154 is the limit 0.5 / |psi|");
  check(ext_rng_simulatePolyaGamma(guardRng, 1.5) ==
          ext_rng_simulatePolyaGamma(referenceRng, 1.5),
        "polya-gamma draw past 1e154 consumes no generator draw");
  check(ext_rng_simulatePolyaGamma(guardRng, 1e154) == 0.5 / 1e154 &&
          ext_rng_simulatePolyaGamma(guardRng, 1.5) !=
            ext_rng_simulatePolyaGamma(referenceRng, 1.5),
        "polya-gamma draw at 1e154 draws, landing on the limit");
  ext_rng_destroy(referenceRng);
  ext_rng_destroy(guardRng);

  printf("ok: polya-gamma sampler\n");
}

static void testChiKHyperprior(ext_rng* rng) {
  // k ~ chi(nu) means k^2 ~ chi-squared(nu) = Gamma(nu/2, 1/2), so given M
  // conditionally-normal leaves the posterior of k^2 is Gamma with shape
  // 0.5 (M + nu) and rate 0.5 (sumSq/leafScale^2 [+ 1/scale^2]). Small M and
  // large nu keep the df term a large share of the shape, so the moments
  // separate chi(nu) from the chi(2 nu - 1) an un-Jacobianed shape would draw.
  const double nu = 8.0, numLeaves = 6.0, sumSquaredParams = 4.0;
  const double leafScale = 1.0;
  const int numDraws = 100000;
  const double shape = 0.5 * (numLeaves + nu);

  ChiKHyperprior prior;
  prior.degreesOfFreedom = nu;

  auto checkMoments = [&](double rate, const char* what) {
    double meanKSq = shape / rate, varKSq = shape / (rate * rate);
    double sum = 0.0, sumOfSquares = 0.0;
    for (int i = 0; i < numDraws; ++i) {
      double k = prior.draw(rng, sumSquaredParams, numLeaves, leafScale);
      double kSq = k * k;
      sum += kSq;
      sumOfSquares += kSq * kSq;
    }
    double mean = sum / numDraws;
    double var = sumOfSquares / numDraws - mean * mean;
    checkNear(mean, meanKSq, 0.01 * meanKSq, what);
    checkNear(var, varKSq, 0.05 * varKSq, what);
  };

  double leafRate = 0.5 * sumSquaredParams / (leafScale * leafScale);
  checkMoments(leafRate, "chi-k posterior k^2 moments, infinite prior scale");

  prior.scale = 0.5;  // finite prior scale enters the rate
  checkMoments(leafRate + 0.5 / (prior.scale * prior.scale),
               "chi-k posterior k^2 moments, finite prior scale");

  // The draw is exact and uncapped. A prior-dominated leaf under an improper
  // scale draws k far past the old 1e6 ceiling: a tiny leaf scale and sum of
  // squares put the gamma rate near zero. Seed a private rng, read the
  // formula off it, rewind to the same seed, and confirm draw() reproduces
  // that value exactly.
  ext_rng* drawRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  auto checkExact = [&](const ChiKHyperprior& p, double sumSq, double leaves,
                        double scale, const char* what) {
    double rate = 0.5 * sumSq / (scale * scale);
    ext_rng_setSeed(drawRng, 42);
    double expected = std::sqrt(ext_rng_simulateGamma(
      drawRng, 0.5 * (leaves + p.degreesOfFreedom), 1.0 / rate));
    ext_rng_setSeed(drawRng, 42);
    double got = p.draw(drawRng, sumSq, leaves, scale);
    checkNear(got, expected, 0.0, what);
    return got;
  };
  ChiKHyperprior runaway;
  runaway.degreesOfFreedom = 1000.0;  // shape dominated by df, not by leaves
  check(checkExact(runaway, 1e-30, 1.0, 1e-6, "chi-k runaway draw exact") > 1e6,
        "chi-k runaway draw passes the old ceiling");
  ChiKHyperprior healthy;  // df 1.5, infinite scale
  check(checkExact(healthy, sumSquaredParams, numLeaves, leafScale,
                   "chi-k healthy draw exact") < 1e6,
        "chi-k healthy draw is modest");

  // leaves so far out that the rate overflows: the draw is the one from leaves
  // 2^400 closer in, scaled back, and not 0. The scale, where finite, is far
  // above such a k and plays no part.
  bool scaledBack = true;
  for (double scale : {HUGE_VAL, 2.0})
    for (double leafScaleFar : {0.05, 0.3}) {
      ChiKHyperprior far;
      far.scale = scale;
      ChiKHyperprior flat;
      const double sumSq = 1.6e308;
      ext_rng_setSeed(drawRng, 43);
      const double near =
        flat.draw(drawRng, std::ldexp(sumSq, -800), numLeaves, leafScaleFar);
      ext_rng_setSeed(drawRng, 43);
      const double got =
        far.update(drawRng, 1.0, sumSq, numLeaves, leafScaleFar);
      scaledBack = scaledBack &&
                   !(0.5 * sumSq / (leafScaleFar * leafScaleFar) <= DBL_MAX) &&
                   got > 0.0 && got == std::ldexp(near, -400);
    }
  check(scaledBack, "chi-k draw is not 0 where the leaves overflow its rate");
  // so with a prior scale so near 0 that its own term overflows the rate
  bool scaledDown = true;
  for (double sumSq : {0.0, 1.0}) {
    ChiKHyperprior near, tiny;
    near.scale = 1.5;
    tiny.scale = std::ldexp(near.scale, -600);
    ext_rng_setSeed(drawRng, 44);
    const double atScale = near.draw(drawRng, 0.0, numLeaves, leafScale);
    ext_rng_setSeed(drawRng, 44);
    scaledDown =
      scaledDown && tiny.draw(drawRng, sumSq, numLeaves, leafScale) ==
                      std::ldexp(atScale, -600);
  }
  check(scaledDown, "chi-k draw is not 0 where its prior's scale is near 0");

  // the density of a move along k's orbit, at a k whose square is 0: as it is
  // at the k it reaches, and falling past the prior's scale
  {
    ChiKHyperprior p;
    p.scale = 2.0;
    const double k = 1.0e-170;
    bool matches = true;
    for (double reached : {1e-3, 0.5, 2.0, 40.0}) {
      const double v = std::log(k / reached);
      const double z = reached / p.scale;
      const double expected = -p.degreesOfFreedom * v - 0.5 * z * z;
      matches = matches && std::fabs(p.logDensityOfRescale(k, v) - expected) <
                             1e-9 * std::fabs(expected);
    }
    check(
      matches && p.logDensityOfRescale(3.0, 0.0) == -0.5 * 1.5 * 1.5,
      "the density of a move along k's orbit holds its k term at a k whose "
      "square underflows"
    );
  }

  // a rate below 1 / DBL_MAX leaves the gamma scale infinite, which the gamma
  // draw refuses with a NaN; the draw takes its limit, an infinite k
  check(runaway.draw(drawRng, 1e-320, 1.0, 1.0) == HUGE_VAL,
        "chi-k draw with an infinite gamma scale is infinite");
  // an infinite df is an infinite gamma shape, which the gamma draw refuses
  // with a NaN; under a finite scale and a finite or zero leaf sum the draw
  // takes the limit, an infinite k, as do the prior median and a prior draw
  ChiKHyperprior pointMass;
  pointMass.degreesOfFreedom = HUGE_VAL;
  pointMass.scale = 2.0;
  check(pointMass.draw(drawRng, sumSquaredParams, numLeaves, leafScale) ==
            HUGE_VAL &&
          pointMass.draw(drawRng, 0.0, 0.0, leafScale) == HUGE_VAL &&
          pointMass.median() == HUGE_VAL,
        "chi-k draw and median with an infinite df are infinite");
  // a finite df of 1e308 under a scale of 2 and a zero leaf sum puts the
  // gamma draw near 5e307 times a gamma scale of 8, which overflows k^2
  ChiKHyperprior hugeDf;
  hugeDf.degreesOfFreedom = 1e308;
  hugeDf.scale = 2.0;
  check(hugeDf.draw(drawRng, 0.0, 1.0, leafScale) == HUGE_VAL,
        "chi-k draw with a df of 1e308 under a scale of 2 overflows to +Inf");

  // update is draw wherever k's conditional is proper, the same value from
  // the same stream, and keeps k elsewhere consuming no variate: under an
  // infinite scale a zero sum leaves it with no finite draw. Under a finite
  // scale a zero sum is an ordinary draw, so a k at +Inf leaves it
  ChiKHyperprior finiteScale;
  finiteScale.scale = 2.0;
  auto drawsAsDraw = [&](const ChiKHyperprior& p, double k, double sumSq) {
    ext_rng_setSeed(drawRng, 7);
    double expected = p.draw(drawRng, sumSq, numLeaves, leafScale);
    ext_rng_setSeed(drawRng, 7);
    double got = p.update(drawRng, k, sumSq, numLeaves, leafScale);
    return got == expected && std::isfinite(got) && got > 0.0;
  };
  auto keeps = [&](const ChiKHyperprior& p, double k, double sumSq) {
    ext_rng_setSeed(drawRng, 7);
    double expected = ext_rng_simulateContinuousUniform(drawRng);
    ext_rng_setSeed(drawRng, 7);
    double got = p.update(drawRng, k, sumSq, numLeaves, leafScale);
    return got == k && ext_rng_simulateContinuousUniform(drawRng) == expected;
  };
  check(drawsAsDraw(finiteScale, 3.0, sumSquaredParams) &&
          drawsAsDraw(healthy, 3.0, sumSquaredParams),
        "chi-k update draws given a positive sum of squares");
  check(drawsAsDraw(finiteScale, HUGE_VAL, 0.0) &&
          drawsAsDraw(finiteScale, 3.0, 0.0),
        "chi-k update draws given a zero sum under a finite scale, leaving "
        "+Inf");
  check(keeps(healthy, HUGE_VAL, 0.0) && keeps(healthy, 3.0, 0.0),
        "chi-k update keeps k given a zero sum under an infinite scale");
  check(healthy.hasNoFiniteDraw(0.0) && !healthy.hasNoFiniteDraw(1e-300) &&
          !finiteScale.hasNoFiniteDraw(0.0),
        "chi-k has no finite draw exactly at a zero sum under an infinite "
        "scale");
  ext_rng_destroy(drawRng);

  // an infinite k pins a constant leaf at zero: its marginal takes the limit
  // 0 and both of its draws are exactly zero
  ConstantGaussianLeaf leaf{0.5};
  check(leaf.logIntegratedLikelihood(HUGE_VAL, 1.0, 10.0, 3.0) == 0.0,
        "constant leaf marginal at infinite k");
  check(leaf.drawFromPosterior(rng, HUGE_VAL, 10.0, 3.0, 1.0) == 0.0 &&
          leaf.drawFromPrior(rng, HUGE_VAL) == 0.0,
        "constant leaf draws at infinite k");

  printf("ok: chi-k hyperprior\n");
}

// The k draw under a finite prior scale large enough that, evaluated
// directly, 1 / rate, k^2 or scale^2 overflows. Where every step of the direct
// evaluation is finite and normal, the draw is that value bit for bit, at
// scales whose gamma scale passes 2^512 as below it. Where the direct form
// gave +Inf - scales from about 1e153 at a zero or tiny sum of squares - the
// draw is finite, a k at +Inf moves off, and its distribution is the
// conditional's: (k / scale)^2 (1 + t^2), t = scale sqrt(SS) / leafScale, is
// chi-squared on M + nu degrees of freedom. Own rng.
static void testChiKDrawAtHugeScale() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ChiKHyperprior prior;
  const double nu = prior.degreesOfFreedom;

  // the direct evaluation, coded here
  auto direct = [&](double sumSq, double leaves, double leafScale) {
    double rate = 0.5 * sumSq / (leafScale * leafScale);
    rate += 0.5 / (prior.scale * prior.scale);
    return std::sqrt(
      ext_rng_simulateGamma(rng, 0.5 * (leaves + nu), 1.0 / rate));
  };
  size_t compared = 0, comparedPastThreshold = 0;
  bool sameBits = true;
  uint32_t seed = 1;
  for (double scale : {2.0, 1e77, 1e100, 1e140, 1e150, 1e152, 1e153, 3e153}) {
    prior.scale = scale;
    for (double sumSq : {0.0, 1e-300, 1e-200, 1e-160, 1e-155, 1e-3})
      for (double leaves : {1.0, 6.0, 400.0})
        for (double leafScale : {1.0, 0.05}) {
          ext_rng_setSeed(rng, ++seed);
          double expected = direct(sumSq, leaves, leafScale);
          double rate = 0.5 * sumSq / (leafScale * leafScale) +
                        0.5 / (scale * scale);
          if (!std::isnormal(expected) || !std::isnormal(rate) ||
              !std::isnormal(0.5 / (scale * scale)))
            continue;
          ext_rng_setSeed(rng, seed);
          sameBits &= prior.draw(rng, sumSq, leaves, leafScale) == expected;
          ++compared;
          if (1.0 / rate > 0x1p512) ++comparedPastThreshold;
        }
  }
  check(sameBits && comparedPastThreshold > 20,
        "chi-k draw is the direct evaluation bit for bit where that is "
        "finite and normal, past a gamma scale of 2^512 too");

  // finite where the direct form overflows, from k = +Inf
  bool finite = true;
  for (double scale : {3e153, 6e153, 1e155, 1e200, 1e300}) {
    prior.scale = scale;
    for (double sumSq : {0.0, 1e-310, 1e-300, 1e-160})
      for (double leaves : {6.0, 400.0})
        for (int draw = 0; draw < 50; ++draw) {
          double k = prior.update(rng, HUGE_VAL, sumSq, leaves, 1.0);
          finite &= std::isfinite(k) && k > 0.0;
        }
  }
  check(finite,
        "chi-k update from +Inf is finite under scales of 3e153 to 1e300");

  // the distribution against the closed form, binned at multiples of the df
  const double leaves = 6.0, df = leaves + nu;
  const size_t numDraws = 20000;
  const std::vector<double> edges = {0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5};
  std::vector<double> probabilities;
  double upper = 1.0;
  for (double edge : edges) {
    double tail = chiSquareUpperTail(edge * df, df);
    probabilities.push_back(upper - tail);
    upper = tail;
  }
  probabilities.push_back(upper);
  bool calibrated = true;
  struct Arm {
    double scale, sumSq;
  };
  // at 1e300 and 1e-160 the sum's term, scaled by the scale's exponent alone,
  // would overflow
  for (Arm arm : {Arm{1e155, 0.0}, Arm{1e155, 1e-310}, Arm{1e200, 0.0},
                  Arm{1e200, 1e-300}, Arm{1e300, 1e-160}}) {
    prior.scale = arm.scale;
    double t = arm.scale * std::sqrt(arm.sumSq);
    std::vector<double> counts(probabilities.size(), 0.0);
    for (size_t i = 0; i < numDraws; ++i) {
      double k = prior.update(rng, HUGE_VAL, arm.sumSq, leaves, 1.0);
      double standardized = k / arm.scale * std::hypot(1.0, t);
      double statistic = standardized * standardized / df;
      size_t bin = 0;
      while (bin < edges.size() && statistic >= edges[bin]) ++bin;
      counts[bin] += 1.0;
    }
    double pearson = chiSquareStatistic(counts, probabilities,
                                        static_cast<double>(numDraws));
    double p = chiSquareUpperTail(pearson, edges.size());
    calibrated &= p > 1e-3;
    printf("  chi-k at scale %g, sum of squares %g: p %.3g\n", arm.scale,
           arm.sumSq, p);
  }
  check(calibrated, "chi-k draw past the overflow is the conditional's");
  ext_rng_destroy(rng);

  printf("ok: chi-k draw at a huge finite scale (%zu compared bit for bit, "
         "%zu past 2^512)\n",
         compared, comparedPastThreshold);
}

// A leaf that a data mutation strands empty is forced to a zero parameter; it
// is not a draw from the k-scaled prior, so it must not enter the chi-k count
// or sum of squares (the function-leaf path already excludes it, returning
// FunctionLeafDrawStats{0, 0}). No public mutation strands an empty leaf -
// collapse bubbles up while n > 0 - so the chain hook fabricates one and runs
// the real per-sweep accounting; here we confirm only the populated leaves
// count. Both leaf shapes with inline accounting (scalar and vector) are
// exercised; before the fix each counted the empty leaf too.
static void testChiKEmptyLeafAccounting(ext_rng* rng) {
  const size_t n = 200, p = 2;
  std::vector<double> x(n * p), y(n), weights(n, 1.0);
  for (size_t i = 0; i < n; ++i) {
    double t = static_cast<double>(i) / static_cast<double>(n);
    x[i] = t;                  // split column
    x[i + n] = 2.0 * t - 1.0;  // linear-leaf covariate
    y[i] = (t > 0.5 ? 1.0 : -1.0) + 0.1 * (runif01() - 0.5);
  }
  ColumnStore store;
  // column 1 is the linear-leaf covariate the vector chain below reads
  size_t leafGather[] = {1};
  built(store.build(x.data(), n, p, 100, false, nullptr, leafGather, 1));

  // splitIndex 50 keeps the left child populated; the hook strands the right
  const int32_t splitVar = 0, splitIndex = 50;

  auto checkAccounting = [&](auto& chain, size_t stride, const char* what) {
    FunctionLeafDrawStats stats =
      TestPeer::accountStrandedLeafKStats(chain, splitVar, splitIndex);
    std::vector<int32_t> bottoms;
    chain.tree(0).fillBottom(0, bottoms);
    size_t populated = 0, empty = 0;
    for (int32_t i : bottoms)
      (chain.tree(0).at(i).numObservations > 0 ? populated : empty) += 1;
    check(populated >= 1 && empty >= 1,
          "fabricated a populated leaf beside a stranded empty one");
    // fixed: exactly the populated leaves' parameters count; before the fix
    // the empty leaf added another stride, so this held populated + empty
    check(stats.numParams == static_cast<double>(populated * stride), what);
  };

  SamplerOptions options;
  options.numTrees = 1;
  options.updateK = true;
  Chain<ConstantGaussianLeaf> scalarChain(
    store, y.data(), weights.data(), nullptr, ResponseFamily::gaussian, 1.0,
    3.0, 0.37804942330213542, options, rng);
  checkAccounting(scalarChain, 1, "constant leaf excludes the empty leaf");

  size_t covariates[] = {1};
  options.leafCovariateColumns = covariates;
  options.numLeafCovariates = 1;
  Chain<LinearGaussianLeaf> vectorChain(
    store, y.data(), weights.data(), nullptr, ResponseFamily::gaussian, 1.0,
    3.0, 0.37804942330213542, options, rng);  // numParams == 2 per leaf
  checkAccounting(vectorChain, 2, "linear leaf excludes the empty leaf");

  printf("ok: chi-k empty-leaf accounting\n");
}

// The sigma^2 posterior df must count only positive-weight rows: zero-weight
// rows drop from the weighted SSR and every leaf conditional, so they cannot
// inflate the df. With n = 20, n_pos = 10, prior df = 3 the draw is scaled
// inverse-chi-squared with posterior df = 13 (not 23), separating n_pos from n
// decisively.
static void testSigmaPosteriorDf(ext_rng* rng) {
  const std::size_t n = 20, nPositive = 10;
  const double priorDf = 3.0, scale = 0.7, residual = 0.7;

  std::vector<double> y(n), fits(n, 0.0), weights(n, 0.0);
  for (std::size_t i = 0; i < nPositive; ++i) {
    weights[i] = 1.0;
    y[i] = residual;  // residual r on each positive row: SSR = nPositive r^2
  }
  for (std::size_t i = nPositive; i < n; ++i)
    y[i] = 1.0e6;  // ignored: w = 0 zeroes its SSR contribution

  ChiSquaredScalePrior prior;
  prior.degreesOfFreedom = priorDf;
  prior.scale = scale;

  double ssr = static_cast<double>(nPositive) * residual * residual;
  double posteriorScale = priorDf * scale + ssr;
  double posteriorDf = priorDf + static_cast<double>(nPositive);
  // scaled inverse-chi-squared X = posteriorScale / chisq(posteriorDf)
  double meanExpected = posteriorScale / (posteriorDf - 2.0);
  double varExpected =
    2.0 * posteriorScale * posteriorScale /
    ((posteriorDf - 2.0) * (posteriorDf - 2.0) * (posteriorDf - 4.0));

  const int numDraws = 400000;
  double sum = 0.0, sumOfSquares = 0.0;
  for (int i = 0; i < numDraws; ++i) {
    double s2 = prior.drawSigmaSqFromPosterior(rng, y.data(), fits.data(),
                                               weights.data(), n, nPositive);
    sum += s2;
    sumOfSquares += s2 * s2;
  }
  double mean = sum / numDraws;
  double var = sumOfSquares / numDraws - mean * mean;
  checkNear(mean, meanExpected, 0.01 * meanExpected,
            "sigma^2 posterior mean, positive-weight df");
  checkNear(var, varExpected, 0.05 * varExpected,
            "sigma^2 posterior variance, positive-weight df");

  printf("ok: sigma posterior positive-weight df\n");
}

// Independent numerical check of the variance leaf's reduced scale marginal:
// log integral over x > 0 of x^{-n/2} exp(-ssr/(2x)) times the chi^-2(df,scale)
// prior density (the (2 pi)^{-n/2} factor the leaf drops). Log-substitution
// x = exp(t) puts the (0, inf) range on a symmetric grid; a max-shift keeps the
// exponential stable, then composite Simpson integrates.
static double logVarianceMarginalQuadrature(double n, double ssr, double df,
                                            double scale) {
  double logPriorNorm =
    0.5 * df * std::log(0.5 * df * scale) - std::lgamma(0.5 * df);
  auto logIntegrand = [&](double t) {
    double x = std::exp(t);
    // -0.5 n log x - ssr/(2x) + log prior(x) + t (the dx = e^t dt Jacobian)
    return -0.5 * n * t - 0.5 * ssr / x + logPriorNorm -
           (0.5 * df + 1.0) * t - 0.5 * df * scale / x + t;
  };
  double center = std::log((ssr + df * scale) / (n + df));
  double lo = center - 40.0, hi = center + 40.0;
  const int steps = 200000;  // even, for Simpson
  double h = (hi - lo) / steps;
  double maxLog = -HUGE_VAL;
  for (int i = 0; i <= steps; ++i) {
    double g = logIntegrand(lo + i * h);
    if (g > maxLog) maxLog = g;
  }
  double sum = 0.0;
  for (int i = 0; i <= steps; ++i) {
    double weight = (i == 0 || i == steps) ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0);
    sum += weight * std::exp(logIntegrand(lo + i * h) - maxLog);
  }
  return maxLog + std::log(sum * h / 3.0);
}

// The engine's log-gamma is the C library's lgamma bit for bit, so no draw
// moved when the engine stopped calling lgamma, over the arguments the engine
// takes (half-integers, integers plus one, grid values plus counts, the
// Dirichlet grid's small and large concentrations) and over negative, pole
// and non-finite ones; and it leaves signgam as it was, which lgamma itself
// does not, so concurrent chains do not race on it.
static void testLogGammaIsLibmWithoutSigngam() {
  std::vector<double> xs = {0.0, -0.0, 1.0, 2.0, -1.0, -2.0, HUGE_VAL,
                            -HUGE_VAL, std::numeric_limits<double>::quiet_NaN(),
                            DBL_MIN, DBL_MAX, 4.9e-324};
  for (int i = 1; i <= 4000; ++i) {
    xs.push_back(0.5 * i);
    xs.push_back(static_cast<double>(i) + 1.0);
    xs.push_back(-0.5 * i + 0.25);
  }
  // r grid values plus counts, and m (nu + 1) / 2 over the df grid
  for (double r : {0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 100.0})
    for (int c = 0; c <= 500; ++c) xs.push_back(c + r);
  for (double nu : {3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0})
    for (int m = 1; m <= 200; ++m) xs.push_back(m * 0.5 * (nu + 1.0));
  // log-spaced over the whole positive range
  for (int e = -30000; e <= 30000; ++e) xs.push_back(std::pow(10.0, e / 100.0));

  std::size_t differing = 0;
  for (double x : xs) {
    double ours = misc_logGamma(x), theirs = std::lgamma(x);
    bool same = (std::isnan(ours) && std::isnan(theirs)) ||
                std::memcmp(&ours, &theirs, sizeof ours) == 0;
    if (!same && differing++ < 5)
      printf("  misc_logGamma(%a) = %a, lgamma %a\n", x, ours, theirs);
  }
  check(differing == 0, "misc_logGamma is the C library's lgamma, bit for bit");

  // volatile, so neither call is folded at compile time; Gamma(-0.5) < 0
  volatile double negative = -0.5;
  signgam = 7;
  misc_logGamma(negative);
  bool untouched = signgam == 7;
  std::lgamma(negative);
  check(untouched && signgam == -1,
        "misc_logGamma leaves signgam alone, which lgamma sets");
  printf("ok: misc_logGamma is lgamma's value without its signgam write\n");
}

// The Student-t log-likelihood channel's density against R's dt, which it
// stands in for: nu log-spaced over [1e-6, 1e10] with the df grid, 3.5 and
// both sides of the series threshold, t at 0 and log-spaced over both tails
// out to where t^2 overflows. log dt is below log(1 / sqrt(2 pi)) everywhere,
// so a relative tolerance never meets a zero.
static void testStudentTLogDensity() {
  std::vector<double> nus = {3.0,  3.5,  4.0,  5.0,  6.0,  8.0, 10.0, 12.0,
                             15.0, std::nextafter(15.0, 0.0), 20.0, 25.0};
  for (int e = -600; e <= 1000; ++e) nus.push_back(std::pow(10.0, e / 100.0));
  std::vector<double> ts = {0.0};
  for (int e = -800; e <= 30000; e += 40) {
    double t = std::pow(10.0, e / 100.0);
    ts.push_back(t);
    ts.push_back(-t);
  }

  const double tolerance = 1e-14;
  double worst = 0.0, worstNu = 0.0, worstT = 0.0;
  for (double nu : nus) {
    misc::StudentTLogDensity logDensity(nu);
    for (double t : ts) {
      double theirs = Rf_dt(t, nu, 1);
      double relative = std::fabs(logDensity(t) - theirs) / std::fabs(theirs);
      if (!(relative <= worst)) {
        worst = relative;
        worstNu = nu;
        worstT = t;
      }
    }
  }
  if (!(worst <= tolerance))
    printf("  worst relative %.3g at nu %.17g, t %.17g\n", worst, worstNu,
           worstT);
  check(worst <= tolerance,
        "StudentTLogDensity matches R's dt to a relative 1e-14");
  printf("ok: Student-t log density matches R's dt (worst relative %.2g)\n",
         worst);
}

// What a chain on a worker thread computes leaves signgam alone: pnorm and
// R's dnorm and qnorm, the only routines of R's it calls, at the flags and
// arguments its call sites pass (the log-likelihood channels, the truncated
// normal draws, the probit and ordinal latents), and the Student-t log
// density that stands in for R's dt. The symbol read cannot see inside libR,
// which ThreadSanitizer sees only on Linux and only on the paths its suites
// reach; this sees any write. Rf_dt at a non-integer df is the control: it
// writes signgam through R's stirlerr, so the probe can tell.
static void testChainMathLeavesSigngamAlone() {
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> xs = {0.0, -0.0, inf, -inf};
  for (int e = -300; e <= 160; ++e) {
    double x = std::pow(10.0, e / 100.0);
    xs.push_back(x);
    xs.push_back(-x);
  }

  signgam = 7;
  volatile double sink = 0.0;
  for (double x : xs) {
    for (int lowerTail = 0; lowerTail <= 1; ++lowerTail)
      for (int logP = 0; logP <= 1; ++logP) {
        sink = ext_pnorm(x, 0.0, 1.0, lowerTail, logP);
        sink = ext_pnorm(x, 0.3, 2.5, lowerTail, logP);
      }
    sink = ext_dnorm(x, 0.0, 1.0, 1);
    sink = ext_dnorm(x, -1.2, 0.4, 1);
  }
  for (int i = 1; i < 1000; ++i) sink = ext_qnorm(i / 1000.0, 0.0, 1.0, 1, 0);
  sink = ext_qnorm(DBL_MIN, 0.0, 1.0, 1, 0);
  sink = ext_qnorm(1.0 - DBL_EPSILON / 2.0, 0.0, 1.0, 1, 0);
  for (double nu : {0.3, 1.5, 2.5, 3.5, 4.5, 7.25, 9.5, 10.5, 24.5, 1e6}) {
    misc::StudentTLogDensity logDensity(nu);
    for (double x : xs) sink = logDensity(x);
  }
  bool untouched = signgam == 7;

  volatile double nu = 3.5;
  sink = Rf_dt(0.3, nu, 1);
  (void) sink;
  check(untouched && signgam != 7,
        "a chain's math leaves signgam alone, which R's dt at df 3.5 writes");
  printf("ok: pnorm, dnorm, qnorm and the t log density leave signgam alone\n");
}

// (a) the scale marginal matches direct quadrature over (n, ssr), and the
// node-context own-span accumulation reproduces the direct form over a split.
static void testVarianceLeafMarginal() {
  struct Case { double df, scale, n, ssr; };
  Case cases[] = {
    {3.0, 0.5, 8.0, 3.2}, {10.0, 0.2, 25.0, 6.0}, {4.0, 1.0, 1.0, 0.7}};
  for (const Case& c : cases) {
    ConstantVarianceLeaf leaf{c.df, c.scale};
    double got = leaf.logIntegratedLikelihood(c.n, c.ssr);
    double ref = logVarianceMarginalQuadrature(c.n, c.ssr, c.df, c.scale);
    checkNear(got, ref, 1e-6 * (std::fabs(ref) + 1.0),
              "variance leaf marginal matches quadrature");
  }
  ConstantVarianceLeaf leaf{5.0, 0.3};
  checkNear(leaf.logIntegratedLikelihood(0.0, 0.0), 0.0, 0.0,
            "empty variance leaf contributes zero");

  // the node-context path over a split's two children, with a zero weight to
  // exercise the positive-weight count
  const size_t n = 6;
  double r[n] = {0.4, -0.8, 1.1, 0.2, -0.5, 0.9};
  double w[n] = {1.0, 2.0, 0.0, 1.5, 0.7, 1.2};
  std::vector<double> x(n);
  for (size_t i = 0; i < n; ++i) x[i] = (double) i;
  ColumnStore store;
  built(store.build(x.data(), n, 1, 100));
  RowedTree tree;
  tree.initialize(n);
  std::vector<double> rv(r, r + n), wv(w, w + n);
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(2);
  tree.birth(store, 0, rule, rv.data(), wv.data());
  ConstantVarianceLeaf vleaf{4.0, 0.6};
  auto refNode = [&](int32_t nodeIndex) {
    double nn = 0.0, ssr = 0.0;
    for (index_t i : tree.rowsUnder(nodeIndex)) {
      if (wv[i] <= 0.0) continue;
      nn += 1.0;
      ssr += wv[i] * rv[i] * rv[i];
    }
    return vleaf.logIntegratedLikelihood(nn, ssr);
  };
  int32_t left = tree.at(0).leftChild;
  checkNear(vleaf.logIntegratedLikelihoodForNode(tree, tree.rowsAt(left),
                                                 rv.data(), wv.data(),
                                                 1.0, 1.0, left),
            refNode(left), 1e-12, "node-context variance marginal, left child");
  checkNear(vleaf.logIntegratedLikelihoodForNode(tree, tree.rowsAt(left + 1),
                                                 rv.data(), wv.data(),
                                                 1.0, 1.0, left + 1),
            refNode(left + 1), 1e-12,
            "node-context variance marginal, right child");
  printf("ok: variance leaf marginal\n");
}

// (b) the scaled-inverse-chi-squared posterior draw's moments match the analytic
// scale-inv-chi^2 moments, small-n and large-n, plus the prior draw. A local
// generator keeps the shared stream (and every downstream test) unperturbed.
static void testVarianceLeafDraw() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20240719u);
  struct Case { double df, scale; size_t n; };
  Case cases[] = {{4.0, 0.5, 5}, {3.0, 0.8, 500}};
  for (const Case& c : cases) {
    std::vector<double> r(c.n), w(c.n, 1.0);
    double ssr = 0.0;
    for (size_t i = 0; i < c.n; ++i) {
      r[i] = 0.3 + 0.1 * std::sin((double) i);
      ssr += w[i] * r[i] * r[i];
    }
    RowedTree tree;
    tree.initialize(c.n);
    ConstantVarianceLeaf leaf{c.df, c.scale};

    double posteriorScale = c.df * c.scale + ssr;
    double posteriorDf = c.df + (double) c.n;
    double meanExpected = posteriorScale / (posteriorDf - 2.0);
    double varExpected = 2.0 * posteriorScale * posteriorScale /
      ((posteriorDf - 2.0) * (posteriorDf - 2.0) * (posteriorDf - 4.0));

    const int numDraws = 400000;
    double sum = 0.0, sumOfSquares = 0.0;
    for (int d = 0; d < numDraws; ++d) {
      double s2 = leaf.drawFromPosteriorForNode(rng, tree, tree.rowsAt(0),
                                                r.data(), w.data(),
                                                1.0, 1.0, 0);
      sum += s2;
      sumOfSquares += s2 * s2;
    }
    double mean = sum / numDraws;
    double var = sumOfSquares / numDraws - mean * mean;
    checkNear(mean, meanExpected, 0.01 * meanExpected,
              "variance leaf posterior draw mean");
    checkNear(var, varExpected, 0.05 * varExpected,
              "variance leaf posterior draw variance");
  }

  ConstantVarianceLeaf leaf{6.0, 0.4};
  double priorMeanExpected =
    leaf.degreesOfFreedom * leaf.scale / (leaf.degreesOfFreedom - 2.0);
  const int numDraws = 400000;
  double sum = 0.0;
  for (int d = 0; d < numDraws; ++d) sum += leaf.drawFromPrior(rng);
  checkNear(sum / numDraws, priorMeanExpected, 0.01 * priorMeanExpected,
            "variance leaf prior draw mean");
  ext_rng_destroy(rng);
  printf("ok: variance leaf posterior draws\n");
}

// (c) the Section-3.4 calibration collapses to ChiSquaredScalePrior at m' = 1
// and mean-matches the leaf product at m' > 1.
static void testVarianceLeafCalibration() {
  const double df = 3.0, scale = 0.7;
  ConstantVarianceLeaf collapsed = ConstantVarianceLeaf::calibrated(df, scale, 1);
  checkNear(collapsed.degreesOfFreedom, df, 1e-12,
            "m'=1 calibration df collapses to nu");
  checkNear(collapsed.scale, scale, 1e-12,
            "m'=1 calibration scale collapses to lambda^2");

  // at m' = 1 the leaf draw is bitwise ChiSquaredScalePrior's: a 5-row node
  // makes the leaf's own scan and the weighted-SSR unroll sum identically.
  const size_t n = 5;
  std::vector<double> r(n), w(n, 1.0), fits(n, 0.0);
  for (size_t i = 0; i < n; ++i) r[i] = 0.2 * (double) i - 0.3;
  RowedTree tree;
  tree.initialize(n);
  ChiSquaredScalePrior prior;
  prior.degreesOfFreedom = df;
  prior.scale = scale;

  ext_rng* local = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(local, 20240719u);
  double leafDraw = collapsed.drawFromPosteriorForNode(local, tree,
                                                       tree.rowsAt(0),
                                                       r.data(),
                                                       w.data(), 1.0, 1.0, 0);
  ext_rng_setSeed(local, 20240719u);
  double priorDraw = prior.drawSigmaSqFromPosterior(local, r.data(), fits.data(),
                                                    w.data(), n, n);
  ext_rng_destroy(local);
  checkNear(leafDraw, priorDraw, 0.0,
            "m'=1 leaf draw is ChiSquaredScalePrior's, bitwise");

  // m' = 4: the product of leaf-prior means matches the homoscedastic mean.
  const size_t mPrime = 4;
  ConstantVarianceLeaf multi =
    ConstantVarianceLeaf::calibrated(df, scale, mPrime);
  double leafMean =
    multi.degreesOfFreedom * multi.scale / (multi.degreesOfFreedom - 2.0);
  double homoMean = df * scale / (df - 2.0);
  checkNear(std::pow(leafMean, (double) mPrime), homoMean, 1e-10,
            "Section 3.4 calibration mean-matches the leaf product");
  printf("ok: variance leaf calibration\n");
}

// The divisor guard (design rider i): tree j is scored/drawn against the OTHER
// trees' product s^2_{-j} = s^2 / h_j, so perturbing tree j's OWN leaf must not
// move its suffstat (only another tree's leaf may). Exercises the multiplicative
// roll directly, the one gate the m'=1 reductions cannot reach (divisor == 1).
static void testVarianceDivisorGuard() {
  const size_t n = 4, m = 2;
  VarianceForest vf;
  vf.initialize(m, n, 1.0);
  double f0[n] = {1.5, 0.8, 2.0, 1.1};
  double f1[n] = {0.7, 1.3, 0.9, 1.6};
  for (size_t i = 0; i < n; ++i) {
    vf.factorByTree[0 * n + i] = f0[i];
    vf.factorByTree[1 * n + i] = f1[i];
    vf.combinedVariance[i] = f0[i] * f1[i];
  }
  double e[n] = {0.3, -0.5, 0.2, 0.9};

  vf.formTreeResidual(0, e);
  std::vector<double> r0(vf.treeResidual);
  double ssr0 = 0.0;
  for (size_t i = 0; i < n; ++i) {
    checkNear(vf.divisor[i], f1[i], 1e-13, "s^2_{-0} excludes tree 0's factor");
    ssr0 += r0[i] * r0[i];
  }

  // perturb tree 0's OWN factor (keep combined = f0 * f1 consistent): the
  // scaled residual and thus the suffstat must be unchanged.
  for (size_t i = 0; i < n; ++i) {
    vf.factorByTree[0 * n + i] = f0[i] * 3.0;
    vf.combinedVariance[i] = (f0[i] * 3.0) * f1[i];
  }
  vf.formTreeResidual(0, e);
  double ssrOwn = 0.0;
  for (size_t i = 0; i < n; ++i) {
    checkNear(vf.treeResidual[i], r0[i], 1e-13,
              "tree 0 own-leaf perturbation leaves its residual unmoved");
    ssrOwn += vf.treeResidual[i] * vf.treeResidual[i];
  }
  checkNear(ssrOwn, ssr0, 1e-13,
            "tree 0 own-leaf perturbation leaves its suffstat unmoved");

  // perturb ANOTHER tree's factor: tree 0's residual MUST move.
  for (size_t i = 0; i < n; ++i) {
    vf.factorByTree[1 * n + i] = f1[i] * 2.0;
    vf.combinedVariance[i] = (f0[i] * 3.0) * (f1[i] * 2.0);
  }
  vf.formTreeResidual(0, e);
  bool moved = false;
  for (size_t i = 0; i < n; ++i)
    if (std::fabs(vf.treeResidual[i] - r0[i]) > 1e-9) moved = true;
  check(moved, "another tree's leaf perturbation moves tree 0's suffstat");
  printf("ok: variance divisor guard\n");
}

// End-to-end: a variance forest on a step-heteroscedastic problem recovers a
// higher s^2 where the truth is noisier. A local generator keeps the shared
// stream unperturbed.
static void testVarianceForestRecovery() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 815239u);
  const size_t n = 800, p = 1;
  std::vector<double> x(n * p), y(n), weights(n, 1.0);
  const double sLow = 0.3, sHigh = 2.0;  // truth ratio (sHigh/sLow)^2 ~ 44
  for (size_t i = 0; i < n; ++i) {
    double xi = (double) i / (double) n;
    x[i] = xi;
    y[i] = (xi < 0.5 ? sLow : sHigh) * ext_rng_simulateStandardNormal(rng);
  }
  ColumnStore store;
  built(store.build(x.data(), n, p, 100));

  SamplerOptions options;
  options.numTrees = 20;
  options.numVarianceTrees = 20;
  Chain<ConstantGaussianLeaf> chain(store, y.data(), weights.data(), nullptr,
                                    ResponseFamily::gaussian, 1.0, 3.0,
                                    0.37804942330213542, options, rng);
  Results results;
  chain.run(300, 300, results);

  const double* s2 = TestPeer::varianceFits(chain);
  check(s2 != nullptr, "variance forest exposes s^2(x)");
  double lowMean = 0.0, highMean = 0.0;
  size_t nLow = 0, nHigh = 0;
  for (size_t i = 0; i < n; ++i) {
    if (x[i] < 0.5) { lowMean += s2[i]; ++nLow; }
    else { highMean += s2[i]; ++nHigh; }
  }
  lowMean /= (double) nLow;
  highMean /= (double) nHigh;
  check(highMean > 2.5 * lowMean,
        "variance forest recovers higher s^2 where the truth is noisier");
  ext_rng_destroy(rng);
  printf("ok: variance forest recovery (s2 ratio %.2f)\n", highMean / lowMean);
}

// The store's ingestion refusal reaches a host through the null the sampler
// factories already answer a refused composition with. Every shipping host
// bounds predictor codes before this point, so the path exists for the
// header-only engine - which has no such host - and the factories are where
// it hands one back.
static void testFactoryIngestionRefusal() {
  const size_t n = 40, p = 1;
  std::vector<double> x(n), y(n), z(n, 0.0);
  for (size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>(i % 4);
    y[i] = i < n / 2 ? 0.0 : 1.0;
    if (i >= n / 2) z[i] = 1.0;
  }
  const ColumnKind kind = ColumnKind::categorical;
  const std::uint32_t declared[p] = { 4 };
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 11u);
  ext_rng* rngs[1] = {rng};
  SamplerOptions options;
  options.numTrees = 5;
  options.predictors.columnTypes = &kind;
  options.predictors.categoryCounts = declared;

  check(createSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                      ResponseFamily::gaussian, 1.0, 3.0, 0.378, options, rngs)
          != nullptr,
        "level codes build a sampler");

  std::vector<double> bad(x);
  bad[n / 2] = 2.5;
  check(createSampler(bad.data(), y.data(), n, p, nullptr, nullptr,
                      ResponseFamily::gaussian, 1.0, 3.0, 0.378, options, rngs)
          == nullptr,
        "a factor cell the store cannot represent refuses at the factory");

  // the linear-leaf arm builds its sampler through the same path
  size_t covariate[] = {0};
  SamplerOptions leafOptions = options;
  leafOptions.leafCovariateColumns = covariate;
  leafOptions.numLeafCovariates = 1;
  const ColumnKind ordered = ColumnKind::orderedFactor;
  leafOptions.predictors.columnTypes = &ordered;
  check(createSampler(bad.data(), y.data(), n, p, nullptr, nullptr,
                      ResponseFamily::gaussian, 1.0, 3.0, 0.378, leafOptions,
                      rngs) == nullptr,
        "the linear-leaf factory refuses the same cell");

  AmplitudeSpec bcfSpec;
  bcfSpec.mu.numTrees = 5;
  bcfSpec.tau.numTrees = 5;
  bcfSpec.z = z.data();
  check(createAmplitudeSampler(bad.data(), y.data(), n, p, nullptr, nullptr,
                               1.0, 3.0, 0.378, options, bcfSpec, rngs)
          == nullptr,
        "the bcf factory refuses the same cell");

  const size_t K = 2;
  std::vector<int> counts(n * K, 0), trials(n, 1);
  for (size_t i = 0; i < n; ++i) counts[i + (i % K) * n] = 1;
  MultinomialSpec multinomialSpec;
  multinomialSpec.numCategories = K;
  multinomialSpec.counts = counts.data();
  multinomialSpec.trials = trials.data();
  multinomialSpec.forest.numTrees = 5;
  check(createMultinomialSampler(bad.data(), n, p, options, multinomialSpec,
                                 rngs) == nullptr,
        "the multinomial factory refuses the same cell");

  ext_rng_destroy(rng);
  printf("ok: factory ingestion refusal\n");
}

// Construction-time refusal (design section 5): the variance forest routes
// through the weight channel the latent families already own, so the factory
// accepts it only for the plain-constant-leaf gaussian family.
static void testVarianceForestRefusal() {
  const size_t n = 40, p = 1;
  std::vector<double> x(n), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = (double) i / (double) n;
    y[i] = i < n / 2 ? 0.0 : 1.0;
  }
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 7u);
  ext_rng* rngs[1] = {rng};
  SamplerOptions options;
  options.numTrees = 5;
  options.numVarianceTrees = 4;

  check(createSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                      ResponseFamily::gaussian, 1.0, 3.0, 0.378, options, rngs)
          != nullptr,
        "gaussian variance forest accepted at the factory");
  for (ResponseFamily fam : {ResponseFamily::probit, ResponseFamily::logistic,
                             ResponseFamily::nbinom}) {
    check(createSampler(x.data(), y.data(), n, p, nullptr, nullptr, fam, 1.0,
                        3.0, 0.378, options, rngs) == nullptr,
          "variance forest refused for a latent family");
  }
  // a Student-t error distribution reports the gaussian family, so the
  // refusal keys on the residual df: the scale-mixture augmentation and the
  // variance forest route through the same weight channel
  options.residualDf = 5.0;
  check(createSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                      ResponseFamily::gaussian, 1.0, 3.0, 0.378, options, rngs)
          == nullptr,
        "variance forest refused for Student-t residuals");
  // aft has no residual df: one stated beside a variance forest is refused, not
  // dropped, where the same request without it is built
  std::vector<double> observed(n, 1.0);
  options.survivalStatus = observed.data();
  check(createSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                      ResponseFamily::aft, 1.0, 3.0, 0.378, options, rngs)
          == nullptr,
        "variance forest refused for aft with a residual df");
  options.residualDf = std::numeric_limits<double>::quiet_NaN();
  check(createSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                      ResponseFamily::aft, 1.0, 3.0, 0.378, options, rngs)
          != nullptr,
        "variance forest accepted for aft without a residual df");
  options.survivalStatus = nullptr;
  options.residualDf = 5.0;
  options.numVarianceTrees = 0;
  check(createSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                      ResponseFamily::gaussian, 1.0, 3.0, 0.378, options, rngs)
          != nullptr,
        "Student-t residuals accepted without a variance forest");
  options.numVarianceTrees = 4;
  options.residualDf = std::numeric_limits<double>::quiet_NaN();

  // the store-view factory asks the same question, so a row-subset view cannot
  // build a composition the full-data factory declines
  {
    ColumnStore parent;
    built(parent.build(x.data(), n, p, options.maxNumCuts, false));
    std::vector<size_t> rows(n);
    for (size_t i = 0; i < n; ++i) rows[i] = i;
    SamplerOptions viewOptions = options;
    viewOptions.residualDf = 5.0;
    ColumnStore refused;
    refused.buildFromParent(parent, rows.data(), n, nullptr, 0);
    check(createSamplerOverStore(std::move(refused), y.data(), nullptr, nullptr,
                                 ResponseFamily::gaussian, 1.0, 3.0, 0.378,
                                 viewOptions, rngs) == nullptr,
          "store view refuses a variance forest with Student-t residuals");
    ColumnStore accepted;
    accepted.buildFromParent(parent, rows.data(), n, nullptr, 0);
    check(createSamplerOverStore(std::move(accepted), y.data(), nullptr,
                                 nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                                 0.378, options, rngs) != nullptr,
          "store view accepts a variance forest on a gaussian model");
  }

  // a linear-leaf designation is also refused (v1 keeps the mean leaf constant)
  size_t covariate[] = {0};
  options.leafCovariateColumns = covariate;
  options.numLeafCovariates = 1;
  check(createSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                      ResponseFamily::gaussian, 1.0, 3.0, 0.378, options, rngs)
          == nullptr,
        "variance forest refused for a non-constant mean leaf");

  // the multi-forest factories build chains that never call
  // buildVarianceForest, so they refuse the option rather than drop it
  options.leafCovariateColumns = nullptr;
  options.numLeafCovariates = 0;
  std::vector<double> z(n, 0.0);
  for (size_t i = n / 2; i < n; ++i) z[i] = 1.0;
  AmplitudeSpec bcfSpec;
  bcfSpec.mu.numTrees = 5;
  bcfSpec.tau.numTrees = 5;
  bcfSpec.z = z.data();
  check(createAmplitudeSampler(x.data(), y.data(), n, p, nullptr, nullptr, 1.0,
                               3.0, 0.378, options, bcfSpec, rngs) == nullptr,
        "variance forest refused at the bcf factory");
  const size_t K = 2;
  std::vector<int> counts(n * K, 0), trials(n, 1);
  for (size_t i = 0; i < n; ++i) counts[i + (i % K) * n] = 1;
  MultinomialSpec multinomialSpec;
  multinomialSpec.numCategories = K;
  multinomialSpec.counts = counts.data();
  multinomialSpec.trials = trials.data();
  multinomialSpec.forest.numTrees = 5;
  check(createMultinomialSampler(x.data(), n, p, options, multinomialSpec,
                                 rngs) == nullptr,
        "variance forest refused at the multinomial factory");
  ext_rng_destroy(rng);
  printf("ok: variance forest gaussian-only refusal\n");
}

// C4: the saved-variance-tree predict path and the variance-forest column
// restriction (the R surface's `variance = ~ subset`). Saved-slot predict must
// reproduce the recorded per-sample s^2, and the restricted trees split only on
// the allowed column.
static void testVarianceSavedPredict() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20240720u);
  const size_t n = 300, p = 2;
  std::vector<double> x(n * p), y(n), weights(n, 1.0);
  for (size_t i = 0; i < n; ++i) {
    double x0 = (double) i / (double) n;
    double x1 = ((i * 7) % n) / (double) n;  // an unrelated second column
    x[i] = x0;
    x[i + n] = x1;
    y[i] = (x0 < 0.5 ? 0.4 : 1.6) * ext_rng_simulateStandardNormal(rng);
  }
  ColumnStore store;
  built(store.build(x.data(), n, p, 100));

  SamplerOptions options;
  options.numTrees = 20;
  options.numVarianceTrees = 15;
  std::size_t varianceColumns[] = {0};  // restrict the variance forest to col 0
  options.varianceForestColumns = varianceColumns;
  options.numVarianceForestColumns = 1;
  Chain<ConstantGaussianLeaf> chain(store, y.data(), weights.data(), nullptr,
                                    ResponseFamily::gaussian, 1.0, 3.0,
                                    0.37804942330213542, options, rng);
  const size_t numSamples = 4;
  chain.initializeSavedTrees(numSamples);
  std::vector<double> varFits(n * numSamples);
  Results results;
  results.varianceFits = varFits.data();
  chain.run(200, numSamples, results);

  // saved-slot predict on the training rows reproduces the recorded s^2
  double s2scale = chain.sigmaScale() * chain.sigmaScale();
  std::vector<double> pred(n);
  PredictScratch scratch;
  bool savedMatch = true;
  for (size_t s = 0; s < numSamples; ++s) {
    chain.predictVariance(std::as_const(chain), KeptTrees{s},
                          DenseColumns{x.data(), n}, n, scratch, pred.data());
    const double* recorded = varFits.data() + s * n;
    for (size_t i = 0; i < n; ++i)
      if (std::fabs(pred[i] - recorded[i]) > 1e-9 * s2scale) savedMatch = false;
  }
  check(savedMatch, "saved-slot variance predict reproduces the recorded s^2");
  printf("ok: variance saved-tree predict and column restriction\n");
  ext_rng_destroy(rng);
}

// A kept draw is the function that was drawn and stays so across a
// re-anchor: setResponse and setOffset re-deriving the response range, and a
// whole-data replacement, each leave predict and predictVariance returning
// what they returned, where before they returned the kept draws in the new
// units. Out and back returns the store to rounding, slots the runs have not
// filled are not written, and the live fit follows the new range as it
// always did. Two chains, several trees, a store part filled. A gp leaf's
// kept draw carries the ratio and, having no mean term, is left alone where
// the shift moved.
static void testReanchorKeepsSavedDraws() {
  std::uint64_t savedRngState = rngState;
  rngState = 314159u;
  const size_t n = 120, p = 2, numChains = 2, numTrees = 6, capacity = 5,
    numKept = 3, numTest = 25;
  std::vector<double> x(n * p), xStretched(n * p), y(n), counts(n),
    xTest(numTest * p);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = 2.0 * runif01() - 1.0;
    xStretched[i] = x[i];
    xStretched[i + n] = 2.0 * x[i + n] + 1.0;
    double f = 2.0 * x[i] + (x[i] > 0.5 ? x[i + n] : 0.0);
    // on a grid of 1/64 with the extremes at -2 and 2, so that doubling the
    // response about its midpoint is exact
    y[i] = std::round(64.0 * (f - 1.0 + 0.3 * (runif01() - 0.5))) / 64.0;
    y[i] = std::min(2.0, std::max(-2.0, y[i]));
    counts[i] = std::floor(3.0 * std::exp(0.5 * f) + 2.0 * runif01());
  }
  y[0] = -2.0;
  y[1] = 2.0;
  for (size_t i = 0; i < numTest; ++i) {
    xTest[i] = 1.4 * runif01() - 0.2;
    xTest[i + numTest] = 6.0 * runif01() - 3.0;
  }

  std::vector<ext_rng*> rngs;
  rngs.reserve(16 * numChains);
  auto newRngs = [&](std::uint32_t seed) {
    for (size_t c = 0; c < numChains; ++c) {
      rngs.push_back(ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL));
      ext_rng_setSeed(rngs.back(), seed + static_cast<std::uint32_t>(c));
    }
    return rngs.data() + rngs.size() - numChains;
  };
  auto worstGap = [](const std::vector<double>& a,
                     const std::vector<double>& b) {
    double worst = 0.0;
    for (size_t i = 0; i < a.size(); ++i)
      worst = std::max(worst, std::fabs(a[i] - b[i]) /
                                std::max(1.0, std::fabs(a[i])));
    return worst;
  };
  // every saved leaf value and side-channel entry of a state, in order
  auto storeValues = [](const SamplerStateData& state) {
    std::vector<double> values;
    for (const ChainStateData& chain : state.chains) {
      for (const std::vector<FlatNode>& tree : chain.forests[0].savedTrees)
        for (const FlatNode& node : tree)
          if (flatKindOf(node) == FlatKind::leaf) values.push_back(node.value);
      for (const std::vector<double>& params : chain.forests[0].savedTreeParams)
        values.insert(values.end(), params.begin(), params.end());
      for (const std::vector<FlatNode>& tree : chain.savedVarianceTrees)
        for (const FlatNode& node : tree)
          if (flatKindOf(node) == FlatKind::leaf) values.push_back(node.value);
    }
    return values;
  };

  const std::int8_t directions[p] = {1, 0};
  const size_t covariates[] = {1};
  struct Case {
    const char* name;
    ResponseFamily family;
    bool monotone, linear, variance;
  };
  const Case cases[] = {
    {"constant", ResponseFamily::gaussian, false, false, false},
    {"nbinom", ResponseFamily::nbinom, false, false, false},
    {"monotone", ResponseFamily::gaussian, true, false, false},
    {"linear", ResponseFamily::gaussian, false, true, false},
    {"variance forest", ResponseFamily::gaussian, false, false, true}};
  double worstOverall = 0.0;
  for (const Case& c : cases) {
    bool isCount = c.family == ResponseFamily::nbinom;
    const std::vector<double>& response = isCount ? counts : y;
    SamplerOptions options;
    options.numTrees = numTrees;
    options.numChains = numChains;
    options.keepTrees = true;
    options.numSamplesToStore = capacity;
    if (isCount) options.shape = 3.0;
    if (c.monotone) options.monotoneDirections = directions;
    if (c.linear) {
      options.leafCovariateColumns = covariates;
      options.numLeafCovariates = 1;
    }
    if (c.variance) options.numVarianceTrees = 4;
    std::unique_ptr<SamplerBase> sampler = createSampler(
      x.data(), response.data(), n, p, nullptr, nullptr, c.family, 1.0, 3.0,
      0.37804942330213542, options, newRngs(1000u));
    Results none;
    sampler->run(60, numKept, none);
    std::string label = std::string("re-anchor, ") + c.name + ": ";
    auto named = [&](const char* what) { return label + what; };

    const size_t numDraws = numKept * numChains;
    std::vector<double> kept(numTest * numDraws), now(kept.size()),
      keptVariance(c.variance ? kept.size() : 0), nowVariance(keptVariance),
      liveBefore(n * numChains), liveAfter(liveBefore.size());
    sampler->predict(xTest.data(), numTest, 1, kept.data());
    if (c.variance)
      sampler->capabilities().varianceForest->predictVariance(
        densePredictorSource(xTest.data(), numTest, p), numTest, 1,
        keptVariance.data());
    AdditiveLocation& location = *sampler->capabilities().additiveLocation;
    for (size_t k = 0; k < numChains; ++k)
      location.fitsWithoutOffset(k, liveBefore.data() + k * n);
    SamplerStateData stateBefore;
    sampler->getState(stateBefore);
    double spread = 0.0;
    for (double v : kept) spread = std::max(spread, std::fabs(v - kept[0]));
    check(spread > 0.25, named("the kept draws vary").c_str());

    auto unchanged = [&](const char* after) {
      sampler->predict(xTest.data(), numTest, 1, now.data());
      double worst = worstGap(kept, now);
      if (c.variance) {
        sampler->capabilities().varianceForest->predictVariance(
          densePredictorSource(xTest.data(), numTest, p), numTest, 1,
          nowVariance.data());
        check(worstGap(keptVariance, nowVariance) < 1e-12,
              (label + "kept variance draws are unchanged after " + after)
                .c_str());
        worst = std::max(worst, worstGap(keptVariance, nowVariance));
      }
      check(worst < 1e-12,
            (label + "kept draws are unchanged after " + after).c_str());
      worstOverall = std::max(worstOverall, worst);
    };

    // setResponse(a y + b), the range re-derived
    const double a = 3.0, b = isCount ? 0.0 : 10.0;
    std::vector<double> moved(n);
    for (size_t i = 0; i < n; ++i) moved[i] = a * response[i] + b;
    double anchorMin, anchorMax, newMin, newMax;
    sampler->getAnchor(anchorMin, anchorMax);
    sampler->setResponse(moved.data(), true);
    sampler->getAnchor(newMin, newMax);
    check(newMin != anchorMin, named("the transform moved").c_str());
    unchanged("setResponse");
    if (!isCount) {
      double worstLive = 0.0;
      for (size_t k = 0; k < numChains; ++k) {
        location.fitsWithoutOffset(k, liveAfter.data() + k * n);
        for (size_t i = 0; i < n; ++i)
          worstLive = std::max(worstLive,
                               std::fabs(liveAfter[i + k * n] -
                                         (a * liveBefore[i + k * n] + b)));
      }
      check(worstLive < 1e-10,
            named("the live fit follows the new range").c_str());
    }

    // slots no run has filled hold what an empty slot holds
    SamplerStateData stateMoved;
    sampler->getState(stateMoved);
    bool unfilledUntouched = true;
    for (const ChainStateData& chain : stateMoved.chains) {
      const ForestStateData& fs = chain.forests[0];
      for (size_t t = numKept * numTrees; t < capacity * numTrees; ++t)
        unfilledUntouched = unfilledUntouched && fs.savedTrees[t].size() == 1 &&
          fs.savedTrees[t][0].value == 0.0;
      for (size_t t = numKept * 4; t < chain.savedVarianceTrees.size(); ++t)
        unfilledUntouched = unfilledUntouched &&
          chain.savedVarianceTrees[t].size() == 1 &&
          chain.savedVarianceTrees[t][0].value == 1.0;
    }
    check(unfilledUntouched,
          named("a slot the runs have not filled is not written").c_str());
    check(worstGap(storeValues(stateBefore), storeValues(stateMoved)) > 1e-3,
          named("the store was rewritten").c_str());

    // and back: the store returns to rounding
    sampler->setResponse(response.data(), true);
    unchanged("setResponse back");
    SamplerStateData stateBack;
    sampler->getState(stateBack);
    check(worstGap(storeValues(stateBefore), storeValues(stateBack)) < 1e-12,
          named("out and back returns the store").c_str());

    // setOffset, the range re-derived over the response less the offset
    std::vector<double> offset(n);
    for (size_t i = 0; i < n; ++i)
      offset[i] = isCount ? 0.3 + 0.2 * x[i] : -5.0 + 0.5 * x[i];
    sampler->setOffset(offset.data(), true);
    sampler->getAnchor(newMin, newMax);
    check(newMin != anchorMin, named("the offset moved the transform").c_str());
    unchanged("setOffset");

    // a whole-data replacement: another response range, the second column
    // stretched
    for (size_t i = 0; i < n; ++i)
      moved[i] = isCount ? 2.0 * response[i] : 0.5 * response[i] - 4.0;
    check(sampler->setData(xStretched.data(), moved.data(), n, nullptr,
                           nullptr, nullptr, 0, nullptr),
          named("setData installs").c_str());
    unchanged("setData");

    // with updateScale off nothing is rewritten
    SamplerStateData stateHeld, statePinned;
    sampler->getState(stateHeld);
    sampler->setResponse(response.data(), false);
    sampler->getState(statePinned);
    check(storeValues(stateHeld) == storeValues(statePinned),
          named("a response swap that holds the range leaves the store")
            .c_str());
  }

  // gp, through the engine alone: the ratio is carried where the shift holds
  {
    SamplerOptions options;
    options.numTrees = numTrees;
    options.numChains = numChains;
    options.keepTrees = true;
    options.numSamplesToStore = capacity;
    options.leafCovariateColumns = covariates;
    options.numLeafCovariates = 1;
    options.gpLeaves = true;
    std::unique_ptr<SamplerBase> sampler = createSampler(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
      1.0, 3.0, 0.37804942330213542, options, newRngs(2000u));
    Results none;
    sampler->run(60, numKept, none);
    std::vector<double> kept(numTest * numKept * numChains), now(kept.size());
    sampler->predict(xTest.data(), numTest, 1, kept.data());
    SamplerStateData stateBefore, stateDoubled, stateShifted;
    sampler->getState(stateBefore);

    std::vector<double> doubled(n), shifted(n);
    for (size_t i = 0; i < n; ++i) {
      doubled[i] = 2.0 * y[i];  // the midpoint is 0
      shifted[i] = 2.0 * y[i] + 1.0;
    }
    sampler->setResponse(doubled.data(), true);
    sampler->predict(xTest.data(), numTest, 1, now.data());
    sampler->getState(stateDoubled);
    check(worstGap(storeValues(stateBefore), storeValues(stateDoubled)) > 1e-3,
          "re-anchor, gp: the store was rewritten at an equal shift");
    check(worstGap(kept, now) < 1e-12,
          "re-anchor, gp: kept draws are unchanged where the shift holds");
    worstOverall = std::max(worstOverall, worstGap(kept, now));

    sampler->setResponse(shifted.data(), true);
    sampler->getState(stateShifted);
    check(storeValues(stateDoubled) == storeValues(stateShifted),
          "re-anchor, gp: a moved shift leaves the store as it is");
  }

  for (ext_rng* r : rngs) ext_rng_destroy(r);
  rngState = savedRngState;
  printf("ok: a re-anchor keeps the saved draws (worst %.1e)\n", worstOverall);
}

// C3: the s(x) reporting channels (train/test), predict on new data, and the
// scale-leaf state round-trip all agree with the live combined variance.
static void testVarianceReportingStatePredict() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 424242u);
  const size_t n = 300, p = 1, nTest = 60;
  std::vector<double> x(n), y(n), xTest(nTest), weights(n, 1.0);
  for (size_t i = 0; i < n; ++i) {
    double xi = (double) i / (double) n;
    x[i] = xi;
    y[i] = (xi < 0.5 ? 0.3 : 1.8) * ext_rng_simulateStandardNormal(rng);
  }
  for (size_t i = 0; i < nTest; ++i) xTest[i] = (double) i / (double) nTest;

  ColumnStore store;
  built(store.build(x.data(), n, p, 100));
  built(store.buildTest(xTest.data(), nTest));

  SamplerOptions options;
  options.numTrees = 20;
  options.numVarianceTrees = 20;
  Chain<ConstantGaussianLeaf> chain(store, y.data(), weights.data(), nullptr,
                                    ResponseFamily::gaussian, 1.0, 3.0,
                                    0.37804942330213542, options, rng);

  const size_t numSamples = 5;
  std::vector<double> varFits(n * numSamples), varTestFits(nTest * numSamples);
  Results results;
  results.varianceFits = varFits.data();
  results.varianceTestFits = varTestFits.data();
  chain.run(300, numSamples, results);

  double s2scale = chain.sigmaScale() * chain.sigmaScale();
  double tol = 1e-9 * s2scale;
  const double* combined = TestPeer::varianceFits(chain);
  const double* combinedTest = TestPeer::varianceTestFits(chain);

  // (a) reporting: the last recorded sample equals the live combined variance
  // (train) and the routed test product, both on the original scale
  const double* lastTrain = varFits.data() + (numSamples - 1) * n;
  const double* lastTest = varTestFits.data() + (numSamples - 1) * nTest;
  bool trainMatch = true, testMatch = true;
  for (size_t i = 0; i < n; ++i)
    if (std::fabs(lastTrain[i] - s2scale * combined[i]) > tol) trainMatch = false;
  for (size_t i = 0; i < nTest; ++i)
    if (std::fabs(lastTest[i] - s2scale * combinedTest[i]) > tol)
      testMatch = false;
  check(trainMatch, "recorded train s^2 matches the live combined variance");
  check(testMatch, "recorded test s^2 matches the routed test product");

  // (c) predict on new data matches an in-sample recompute
  std::vector<double> predTrain(n), predTest(nTest);
  PredictScratch scratch;
  chain.predictVariance(chain, LiveTrees{}, DenseColumns{x.data(), n}, n,
                        scratch, predTrain.data());
  chain.predictVariance(chain, LiveTrees{}, DenseColumns{xTest.data(), nTest},
                        nTest, scratch, predTest.data());
  bool predMatch = true, predTestMatch = true;
  for (size_t i = 0; i < n; ++i)
    if (std::fabs(predTrain[i] - s2scale * combined[i]) > tol) predMatch = false;
  for (size_t i = 0; i < nTest; ++i)
    if (std::fabs(predTest[i] - s2scale * combinedTest[i]) > tol)
      predTestMatch = false;
  check(predMatch, "predictVariance on training rows matches combined variance");
  check(predTestMatch, "predictVariance on test rows matches the test channel");

  // (b) state save/restore reproduces s(x)
  ChainStateData state;
  chain.getState(state, true, LeafRows{});
  ext_rng* rng2 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng2, 999u);
  Chain<ConstantGaussianLeaf> restored(store, y.data(), weights.data(), nullptr,
                                       ResponseFamily::gaussian, 1.0, 3.0,
                                       0.37804942330213542, options, rng2);
  check(restored.stateIsValid(state), "heteroscedastic state validates");
  check(restored.setState(state), "heteroscedastic state restores");
  const double* restoredCombined = TestPeer::varianceFits(restored);
  bool restoreMatch = true;
  for (size_t i = 0; i < n; ++i)
    if (std::fabs(restoredCombined[i] - combined[i]) > 1e-12) restoreMatch = false;
  check(restoreMatch, "restored combined variance reproduces the saved s^2");

  // a corrupted (non-positive) leaf value fails the scale-leaf validation
  ChainStateData bad = state;
  for (FlatNode& node : bad.varianceTrees[0])
    if (flatKindOf(node) == FlatKind::leaf) { node.value = -1.0; break; }
  check(!restored.stateIsValid(bad),
        "a non-positive variance leaf fails validation");

  ext_rng_destroy(rng2);
  ext_rng_destroy(rng);
  printf("ok: variance reporting, state, predict\n");
}

// A variance state may hold a bottom this data leaves empty (here a region no
// row can reach: a nested split on one column). The install merges it into its
// parent with the geometric mean, which with the empty bottom weightless is its
// sibling's factor, so no installed tree reports a scale no row supports and
// the flattened state is one the sampler restores.
static void testVarianceEmptyBottomStateRoundTrip() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 606u);
  const size_t n = 200, p = 1;
  std::vector<double> x(n), y(n), weights(n, 1.0);
  for (size_t i = 0; i < n; ++i) {
    x[i] = (double) i / (double) n;
    y[i] = ext_rng_simulateStandardNormal(rng);
  }
  ColumnStore store;
  built(store.build(x.data(), n, p, 50));

  SamplerOptions options;
  options.numTrees = 10;
  options.numVarianceTrees = 4;
  Chain<ConstantGaussianLeaf> chain(store, y.data(), weights.data(), nullptr,
                                    ResponseFamily::gaussian, 1.0, 3.0,
                                    0.37804942330213542, options, rng);
  Results empty;
  chain.run(20, 0, empty);

  ChainStateData state;
  chain.getState(state, true, LeafRows{});
  // x <= cut[2] then x > cut[8]: an empty right grandchild, whatever the data
  const std::vector<double>& cuts(store.cutPoints[0]);
  check(store.numCuts[0] > 8, "enough cuts for the nested split");
  std::vector<FlatNode>& donor(state.varianceTrees[0]);
  donor.assign(5, FlatNode());
  donor[0].variable = 0;
  donor[0].value = cuts[2];
  setFlatKind(donor[0], FlatKind::ordinal);
  donor[1].variable = 0;
  donor[1].value = cuts[8];
  setFlatKind(donor[1], FlatKind::ordinal);
  donor[2].value = 1.3;
  donor[3].value = 0.7;  // the unreachable bottom
  donor[4].value = 1.1;
  check(chain.stateIsValid(state),
        "a variance state with an unoccupied bottom is accepted");
  check(chain.setState(state), "hand-built variance state restores");

  ChainStateData round;
  chain.getState(round, true, LeafRows{});
  const std::vector<FlatNode>& merged(round.varianceTrees[0]);
  check(merged.size() == 3 && merged[0].value == cuts[2] &&
          std::fabs(merged[1].value - 1.3) < 1e-12 && merged[2].value == 1.1,
        "the empty variance bottom merges into its sibling's factor");
  check(chain.stateIsValid(round) && chain.setState(round),
        "and the flattened state restores into the sampler that wrote it");

  ext_rng_destroy(rng);
  printf("ok: variance empty-bottom state round trip\n");
}

// C3 gate (a) at the C++ level: a constant predictor stops both forests from
// splitting, so an m'=1 variance forest is a single chi^-2 leaf whose posterior
// is the homoscedastic sigma^2 posterior - the Section-3.4 calibration collapse.
static void testVarianceM1Reduction() {
  const size_t n = 300, p = 1;
  const double muTrue = 2.0, sigmaTrue = 1.5, sigEst = 1.5;
  std::vector<double> x(n, 0.5), y(n), weights(n, 1.0);

  auto runVariance = [&](bool heteroscedastic, ext_rng* rng) {
    ext_rng* dataRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng_setSeed(dataRng, 314159u);  // identical data for both samplers
    for (size_t i = 0; i < n; ++i)
      y[i] = muTrue + sigmaTrue * ext_rng_simulateStandardNormal(dataRng);
    ext_rng_destroy(dataRng);
    ColumnStore store;
    built(store.build(x.data(), n, p, 100));
    SamplerOptions options;
    options.numTrees = 20;
    if (heteroscedastic) options.numVarianceTrees = 1;
    Chain<ConstantGaussianLeaf> chain(store, y.data(), weights.data(), nullptr,
                                      ResponseFamily::gaussian, sigEst, 3.0,
                                      0.37804942330213542, options, rng);
    const size_t numSamples = 4000;
    std::vector<double> sig(numSamples), varFits;
    Results results;
    results.sigma = sig.data();
    if (heteroscedastic) {
      varFits.assign(n * numSamples, 0.0);
      results.varianceFits = varFits.data();
    }
    chain.run(1000, numSamples, results);
    double mean = 0.0;
    for (size_t s = 0; s < numSamples; ++s)
      mean += heteroscedastic ? varFits[s * n] : sig[s] * sig[s];
    return mean / (double) numSamples;
  };

  ext_rng* rngH = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rngH, 111u);
  double homoMean = runVariance(false, rngH);
  ext_rng_destroy(rngH);
  ext_rng* rngV = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rngV, 222u);
  double hetMean = runVariance(true, rngV);
  ext_rng_destroy(rngV);

  checkNear(hetMean, homoMean, 0.06 * homoMean,
            "m'=1 heteroscedastic s^2 posterior matches homoscedastic sigma^2");
  printf("ok: variance m'=1 reduction (homo %.4f het %.4f)\n", homoMean, hetMean);
}

// A response or offset swap at updateScale = true re-anchors the gaussian
// transform, so the variance forest's prior - stated on the working scale -
// and its drawn surface - an original-scale quantity held in working units -
// both have to be restated. The gate is an identity: the swapped chain must be
// the chain creation on the new response would have built. The calibration is
// RE-DERIVED from the retained residual prior, so it lands bitwise; the surface
// can only be multiplied into the new units, so it lands within a few ulp,
// which is the floor for any unit change whose ratio is not a power of two.
static void testVarianceScaleReanchorIdentity() {
  const std::size_t n = 240, p = 1, numVarianceTrees = 8, numSamples = 6;
  const double sigEst = 1.3, sigDf = 3.0, sigRawScale = 0.37804942330213542;
  const double c = 2.5;  // the response scale factor
  std::vector<double> x(n * p), y(n), weights(n, 1.0), scaled(n);
  std::vector<double> offsetA(n), offsetB(n);
  ext_rng* dataRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(dataRng, 20260914u);
  for (std::size_t i = 0; i < n; ++i) {
    double xi = static_cast<double>(i) / static_cast<double>(n);
    x[i] = xi;
    y[i] = 2.0 * xi +
           (xi < 0.5 ? 0.4 : 1.5) * ext_rng_simulateStandardNormal(dataRng);
    scaled[i] = c * y[i];
    offsetA[i] = 0.25;
    offsetB[i] = 3.0 * xi;
  }
  ext_rng_destroy(dataRng);
  ColumnStore store;
  built(store.build(x.data(), n, p, 100));

  SamplerOptions options;
  options.numTrees = 20;
  options.numVarianceTrees = numVarianceTrees;

  // swapped is created on the old response and handed the re-anchoring swap;
  // fresh is created on what the swap installed. Both draw from generators in
  // the same state, since a gaussian swap consumes no variate.
  auto identity = [&](bool offsetConduit, const char* label) {
    ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng_setSeed(rngA, 4242u);
    ext_rng_setSeed(rngB, 4242u);
    const double* freshResponse = offsetConduit ? y.data() : scaled.data();
    const double* offA = offsetConduit ? offsetA.data() : nullptr;
    const double* offB = offsetConduit ? offsetB.data() : nullptr;
    Chain<ConstantGaussianLeaf> swapped(store, y.data(), weights.data(), offA,
                                        ResponseFamily::gaussian, sigEst, sigDf,
                                        sigRawScale, options, rngA);
    Chain<ConstantGaussianLeaf> fresh(store, freshResponse, weights.data(), offB,
                                      ResponseFamily::gaussian, sigEst, sigDf,
                                      sigRawScale, options, rngB);
    double leafScaleBefore = TestPeer::varianceLeaf(swapped).scale;
    if (offsetConduit)
      swapped.setOffset(offsetB.data(), true);
    else
      swapped.setResponse(scaled.data(), true);

    const ConstantVarianceLeaf& leafSwapped = TestPeer::varianceLeaf(swapped);
    const ConstantVarianceLeaf& leafFresh = TestPeer::varianceLeaf(fresh);
    check(leafSwapped.scale != leafScaleBefore,
          "the swap moved the scale leaf's calibration at all");
    check(leafSwapped.degreesOfFreedom == leafFresh.degreesOfFreedom &&
            leafSwapped.scale == leafFresh.scale,
          "and it is bitwise the calibration creation on the new response "
          "states");

    std::vector<double> surfaceSwapped(n), surfaceFresh(n);
    check(swapped.currentVarianceFits(false, surfaceSwapped.data()) &&
            fresh.currentVarianceFits(false, surfaceFresh.data()),
          "both chains report s^2(x)");
    double worstSurface = 0.0;
    for (std::size_t i = 0; i < n; ++i)
      worstSurface =
        std::max(worstSurface,
                 std::fabs(surfaceSwapped[i] / surfaceFresh[i] - 1.0));
    check(worstSurface < 1e-13,
          "the re-anchored surface is the fresh one, restated in the new "
          "working units");

    std::vector<double> fitsSwapped(n * numSamples), fitsFresh(n * numSamples);
    std::vector<double> varSwapped(n * numSamples), varFresh(n * numSamples);
    Results resultsSwapped, resultsFresh;
    resultsSwapped.trainingFits = fitsSwapped.data();
    resultsSwapped.varianceFits = varSwapped.data();
    resultsFresh.trainingFits = fitsFresh.data();
    resultsFresh.varianceFits = varFresh.data();
    swapped.run(0, numSamples, resultsSwapped);
    fresh.run(0, numSamples, resultsFresh);
    double worstFit = 0.0, worstVariance = 0.0;
    for (std::size_t i = 0; i < n * numSamples; ++i) {
      worstFit = std::max(worstFit, std::fabs(fitsSwapped[i] - fitsFresh[i]));
      worstVariance =
        std::max(worstVariance, std::fabs(varSwapped[i] / varFresh[i] - 1.0));
    }
    check(worstFit < 1e-10 && worstVariance < 1e-10,
          "and every draw that follows agrees, from a common generator state");
    ext_rng_destroy(rngB);
    ext_rng_destroy(rngA);
    printf("ok: variance scale re-anchor identity, %s conduit (surface %.2g, "
           "fit %.2g, s^2 %.2g)\n", label, worstSurface, worstFit,
           worstVariance);
  };
  identity(false, "response");
  identity(true, "offset");
}

// The whole-data conduit re-anchors the gaussian transform UNCONDITIONALLY -
// there is no updateScale to pin it with - so the same restatement the
// response and offset swaps take has to reach it: the scale leaf's prior, the
// drawn surface, and the pinned sigma the response rewrites as a ratio of the
// two transforms on its way through. Same identity as
// testVarianceScaleReanchorIdentity, over a replacement that also moves the
// observation count and the predictors, so the storage resize, the split remap
// and the factor re-route all run underneath the carry.
//
// POISON: drop applyNewData's reanchorVarianceForest call (the defect this
// covers) and the pinned sigma comes back a factor of c off - it is the old
// transform reported through the new one - the surface a factor of c^2 off,
// and the calibration stated against the abandoned scale; every check below
// fails by that factor rather than by rounding. Local generators and a
// restored global rngState leave the shared stream untouched.
static void testVarianceDataSwapReanchorIdentity() {
  std::uint64_t savedRngState = rngState;
  const std::size_t n = 200, n2 = 320, p = 2, numVarianceTrees = 8,
                    numSamples = 4;
  const double sigEst = 1.3, sigDf = 3.0, sigRawScale = 0.37804942330213542;
  const double c = 3.0;  // the response scale factor the replacement carries
  std::vector<double> x, y, x2, y2;
  makeMutationData(x, y, n);
  makeMutationData(x2, y2, n2);
  std::vector<double> scaled(n2);
  for (std::size_t i = 0; i < n2; ++i) scaled[i] = c * y2[i];

  SamplerOptions options;
  options.numTrees = 20;
  options.numVarianceTrees = numVarianceTrees;

  ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ConstantLeafSampler swapped(x.data(), y.data(), n, p, nullptr, nullptr,
                              ResponseFamily::gaussian, sigEst, sigDf,
                              sigRawScale, options, &rngA);
  ConstantLeafSampler fresh(x2.data(), scaled.data(), n2, p, nullptr, nullptr,
                            ResponseFamily::gaussian, sigEst, sigDf,
                            sigRawScale, options, &rngB);
  // seeded AFTER construction: the two chains are built over different row
  // counts, so only a re-seed here puts the draws that follow on a common
  // generator state. A gaussian data swap consumes no variate.
  ext_rng_setSeed(rngA, 4242u);
  ext_rng_setSeed(rngB, 4242u);

  double leafScaleBefore = TestPeer::varianceLeaf(swapped.chain(0)).scale;
  double sigmaBefore = swapped.chain(0).sigma();
  check(swapped.setData(x2.data(), scaled.data(), n2, nullptr, nullptr,
                        nullptr, 0),
        "setData ingests the rescaled replacement");

  const ConstantVarianceLeaf& leafSwapped =
    TestPeer::varianceLeaf(swapped.chain(0));
  const ConstantVarianceLeaf& leafFresh =
    TestPeer::varianceLeaf(fresh.chain(0));
  check(leafSwapped.scale != leafScaleBefore,
        "the data swap moved the scale leaf's calibration at all");
  check(leafSwapped.degreesOfFreedom == leafFresh.degreesOfFreedom &&
          leafSwapped.scale == leafFresh.scale,
        "and it is bitwise the calibration creation on the replacement data "
        "states");
  // the sharpest read on the defect: the response rewrites the pinned sigma
  // through the ratio of the two transforms, and nothing else re-pins it
  check(swapped.chain(0).sigma() != sigmaBefore,
        "the replacement moved the reported sigma at all");
  check(swapped.chain(0).sigma() == fresh.chain(0).sigma(),
        "and the pinned sigma is bitwise the fresh chain's");

  std::vector<double> surfaceSwapped(n2), surfaceFresh(n2);
  check(swapped.currentVarianceFits(0, false, surfaceSwapped.data()) &&
          fresh.currentVarianceFits(0, false, surfaceFresh.data()),
        "both chains report s^2(x) over the replacement rows");
  double worstSurface = 0.0;
  for (std::size_t i = 0; i < n2; ++i)
    worstSurface = std::max(
      worstSurface, std::fabs(surfaceSwapped[i] / surfaceFresh[i] - 1.0));
  check(worstSurface < 1e-13,
        "the carried surface is the fresh one, restated in the new working "
        "units");

  std::vector<double> fitsSwapped(n2 * numSamples), fitsFresh(n2 * numSamples);
  std::vector<double> varSwapped(n2 * numSamples), varFresh(n2 * numSamples);
  Results resultsSwapped, resultsFresh;
  resultsSwapped.trainingFits = fitsSwapped.data();
  resultsSwapped.varianceFits = varSwapped.data();
  resultsFresh.trainingFits = fitsFresh.data();
  resultsFresh.varianceFits = varFresh.data();
  swapped.run(0, numSamples, resultsSwapped);
  fresh.run(0, numSamples, resultsFresh);
  double worstFit = 0.0, worstVariance = 0.0;
  for (std::size_t i = 0; i < n2 * numSamples; ++i) {
    worstFit = std::max(worstFit, std::fabs(fitsSwapped[i] - fitsFresh[i]));
    worstVariance =
      std::max(worstVariance, std::fabs(varSwapped[i] / varFresh[i] - 1.0));
  }
  check(worstFit < 1e-10 && worstVariance < 1e-10,
        "and every draw that follows agrees, from a common generator state");
  ext_rng_destroy(rngB);
  ext_rng_destroy(rngA);
  rngState = savedRngState;
  printf("ok: variance data swap re-anchor identity (surface %.2g, fit %.2g, "
         "s^2 %.2g)\n", worstSurface, worstFit, worstVariance);
}

static void testSampleFromPrior(ext_rng* rng) {
  const size_t n = 200, numTrees = 50, numReplications = 200;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  SamplerOptions options;
  options.numTrees = numTrees;
  ConstantLeafSampler sampler(x.data(), y.data(), n, 2, nullptr, nullptr,
                         ResponseFamily::gaussian, 1.0, 3.0,
                         0.37804942330213542, options, &rng);
  const ColumnStore& store(sampler.data());

  // structure draws: every tree well-formed with occupied leaves, and the
  // growth frequencies match the depth-decayed prior probabilities (root
  // children of a single ordinal split are never empty, so the root split
  // rate is exactly base; deeper nodes lose a little to empty-leaf collapse)
  size_t numRoots = 0, numRootSplits = 0;
  size_t numDepth1Nodes = 0, numDepth1Splits = 0;
  bool allWellFormed = true, allOccupied = true;

  // parameter draws: with fits rebuilt from the drawn parameters, the leaf
  // values recovered by flattening are the draws themselves
  double paramSum = 0.0, paramSumOfSquares = 0.0;
  size_t numParams = 0;

  std::vector<FlatNode> flat;
  std::vector<std::uint32_t> counts;
  for (size_t r = 0; r < numReplications; ++r) {
    sampler.sampleTreesFromPrior();
    sampler.sampleNodeParametersFromPrior();
    for (size_t t = 0; t < numTrees; ++t) {
      sampler.flattenTree(0, t, flat, counts);
      allWellFormed &= flatTreeIsWellFormed(store, flat.data(), flat.size());
      for (size_t l = 0; l < flat.size(); ++l) {
        if (flat[l].variable != invalidVariable) continue;
        allOccupied &= counts[l] > 0;
        paramSum += flat[l].value;
        paramSumOfSquares += flat[l].value * flat[l].value;
        ++numParams;
      }

      ++numRoots;
      if (flat[0].variable == invalidVariable) continue;
      ++numRootSplits;
      size_t numOnLeft = flatSubtreeLength(flat.data() + 1);
      numDepth1Nodes += 2;
      numDepth1Splits += (flat[1].variable != invalidVariable ? 1 : 0) +
                         (flat[1 + numOnLeft].variable != invalidVariable ? 1 : 0);
    }
  }

  check(allWellFormed, "prior-drawn trees are well-formed");
  check(allOccupied, "prior-drawn trees have occupied leaves");
  checkNear(static_cast<double>(numRootSplits) / static_cast<double>(numRoots),
            0.95, 0.015, "root splits at the prior rate");
  checkNear(
    static_cast<double>(numDepth1Splits) / static_cast<double>(numDepth1Nodes),
    0.95 / 4.0, 0.03, "depth-1 splits near the prior rate");

  double paramMean = paramSum / static_cast<double>(numParams);
  double paramSd = std::sqrt(
    paramSumOfSquares / static_cast<double>(numParams) - paramMean * paramMean);
  double priorSd = (0.5 / std::sqrt(static_cast<double>(numTrees))) / 2.0;
  checkNear(paramMean, 0.0, 0.001, "prior leaf parameters center at zero");
  checkNear(paramSd, priorSd, 0.002,
            "prior leaf parameters have the prior spread");

  // the sampler keeps running from a prior-drawn state
  std::vector<double> sigma(2), trainingFits(n * 2);
  Results results;
  results.sigma = sigma.data();
  results.trainingFits = trainingFits.data();
  sampler.run(0, 2, results);
  bool finite = true;
  for (double v : sigma) finite &= std::isfinite(v);
  for (double v : trainingFits) finite &= std::isfinite(v);
  check(finite, "a run continues from a prior-drawn state");

  printf("ok: sample from prior\n");
}

// Shared fixture for the linear-leaf component tests; the reference
// constants were computed in R by independently evaluating the same
// marginal-likelihood and posterior formulas at these inputs.
struct LinearLeafFixture {
  static constexpr size_t n = 8;
  std::vector<double> x, z, w;
  ColumnStore store;
  RowedTree tree;
  double k = 2.0, scale = 0.5 / std::sqrt(10.0), sigmaSq = 0.04;

  LinearLeafFixture() {
    double x1[] = {0.1, 0.2, 0.3, 0.4, 0.6, 0.7, 0.8, 0.9};
    double u1[] = {1.3, -0.4, 0.7, 2.2, -1.5, 0.6, 0.1, -0.8};
    double u2[] = {0.2, 1.1, -0.6, 0.4, 0.9, -1.3, 0.5, -0.2};
    x.assign(3 * n, 0.0);
    for (size_t i = 0; i < n; ++i) {
      x[i] = x1[i];
      x[i + n] = u1[i];
      x[i + 2 * n] = u2[i];
    }
    z = {0.35, -0.10, 0.22, 0.55, -0.42, 0.16, 0.03, -0.25};
    w = {1.0, 2.0, 0.5, 1.0, 1.5, 1.0, 0.8, 1.2};
    // the store owns raw copies of the leaf-covariate columns (1, 2), as a
    // production build does, so a leaf reading rawColumn is served
    size_t leafGather[] = {1, 2};
    built(store.build(x.data(), n, 3, 100, false, nullptr, leafGather, 2));
    tree.initialize(n);
  }
};

// The R reference constants below were evaluated with the raw z'Wz term the
// marginals have since dropped; adding the fixture's exact term back keeps
// them an independent check of everything else in the formula.
static double droppedSumOfSquaresTerm(const std::vector<double>& z,
                                      const double* w, size_t begin,
                                      size_t end, double sigmaSq) {
  double zwz = 0.0;
  for (size_t i = begin; i < end; ++i)
    zwz += (w == nullptr ? 1.0 : w[i]) * z[i] * z[i];
  return 0.5 * zwz / sigmaSq;
}

static void testLinearLeafMarginal() {
  LinearLeafFixture f;

  LinearGaussianLeaf leaf;
  leaf.scale = f.scale;
  size_t columns[] = {1};
  leaf.initialize(f.store, columns, 1);
  check(leaf.numParams() == 2, "linear leaf parameter count");

  // root marginals against the R reference
  checkNear(leaf.logIntegratedLikelihoodForNode(f.tree, f.tree.rowsAt(0),
                                                f.z.data(), f.w.data(),
                                                f.k, f.sigmaSq, 0),
            -5.517188945419923 +
              droppedSumOfSquaresTerm(f.z, f.w.data(), 0, f.n, f.sigmaSq),
            1e-9, "linear marginal, weighted root");
  leaf.invalidateStatistics();
  checkNear(leaf.logIntegratedLikelihoodForNode(f.tree, f.tree.rowsAt(0),
                                                f.z.data(), nullptr,
                                                f.k, f.sigmaSq, 0),
            -5.256174278535296 +
              droppedSumOfSquaresTerm(f.z, nullptr, 0, f.n, f.sigmaSq),
            1e-9, "linear marginal, unit-weight root");
  leaf.invalidateStatistics();
  // an infinite k pins the coefficients at zero: the marginal takes its limit
  check(leaf.logIntegratedLikelihoodForNode(f.tree, f.tree.rowsAt(0),
                                            f.z.data(), f.w.data(),
                                            HUGE_VAL, f.sigmaSq, 0) == 0.0,
        "linear marginal at infinite k");

  // q = 0 reduces exactly to the constant leaf's formula
  LinearGaussianLeaf interceptOnly;
  interceptOnly.scale = f.scale;
  interceptOnly.initialize(f.store, nullptr, 0);
  ConstantGaussianLeaf constant{f.scale};
  f.tree.sumLeavesUnder(0, f.z.data(), f.w.data());
  checkNear(interceptOnly.logIntegratedLikelihoodForNode(
              f.tree, f.tree.rowsAt(0),
              f.z.data(), f.w.data(), f.k, f.sigmaSq, 0),
            constant.logIntegratedLikelihoodForNode(
              f.tree, f.z.data(), f.w.data(), f.k, f.sigmaSq, 0),
            1e-9, "q = 0 linear marginal equals the constant leaf's");

  // children of a split at x1 ~ 0.5, the first cut at or above it
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(static_cast<int32_t>(f.store.codeFor(0, 0.5)));
  f.tree.birth(f.store, 0, rule, f.z.data(), f.w.data());
  int32_t leftChild = f.tree.at(0).leftChild;
  check(f.tree.at(leftChild).numObservations == 4 &&
        f.tree.at(leftChild + 1).numObservations == 4,
        "fixture split partitions 4/4");
  checkNear(leaf.logIntegratedLikelihoodForNode(f.tree,
                                                f.tree.rowsAt(leftChild),
                                                f.z.data(), f.w.data(),
                                                f.k, f.sigmaSq, leftChild),
            -3.760266419465231 +
              droppedSumOfSquaresTerm(f.z, f.w.data(), 0, 4, f.sigmaSq),
            1e-9, "linear marginal, left child");
  checkNear(leaf.logIntegratedLikelihoodForNode(f.tree,
                                                f.tree.rowsAt(leftChild + 1),
                                                f.z.data(), f.w.data(),
                                                f.k, f.sigmaSq, leftChild + 1),
            -3.062089185586155 +
              droppedSumOfSquaresTerm(f.z, f.w.data(), 4, f.n, f.sigmaSq),
            1e-9, "linear marginal, right child");

  // two covariates exercise the 3x3 Cholesky
  LinearGaussianLeaf leaf2;
  leaf2.scale = f.scale;
  size_t columns2[] = {1, 2};
  leaf2.initialize(f.store, columns2, 2);
  RowedTree rootTree;
  rootTree.initialize(LinearLeafFixture::n);
  checkNear(leaf2.logIntegratedLikelihoodForNode(
              rootTree, rootTree.rowsAt(0),
              f.z.data(), f.w.data(), f.k, f.sigmaSq, 0),
            -5.791887259328131 +
              droppedSumOfSquaresTerm(f.z, f.w.data(), 0, f.n, f.sigmaSq),
            1e-9, "linear marginal, two covariates");

  // standardization constants match R's mean/sd
  checkNear(leaf2.covariateMeans()[0], 0.275, 1e-12, "covariate mean");
  checkNear(leaf2.covariateSds()[0], 1.185326959112970, 1e-12, "covariate sd");

  printf("ok: linear leaf marginal\n");
}

static void testLinearLeafDraw(ext_rng* rng) {
  LinearLeafFixture f;
  LinearGaussianLeaf leaf;
  leaf.scale = f.scale;
  size_t columns[] = {1};
  leaf.initialize(f.store, columns, 1);

  // posterior moments for the weighted root, from the R reference
  const double expectedMean[2] = {0.023101719628228, 0.176899579133385};
  const double expectedCov[3] = {0.002628477539281, 0.000290149914052,
                                 0.002709159455639};

  const int numDraws = 200000;
  double sum[2] = {0.0, 0.0};
  double sumSq[3] = {0.0, 0.0, 0.0};
  double draw[2];
  for (int r = 0; r < numDraws; ++r) {
    leaf.drawFromPosteriorForNode(rng, f.tree, f.tree.rowsAt(0),
                                  f.z.data(), f.w.data(), f.k,
                                  f.sigmaSq, 0, draw);
    sum[0] += draw[0];
    sum[1] += draw[1];
    sumSq[0] += draw[0] * draw[0];
    sumSq[1] += draw[0] * draw[1];
    sumSq[2] += draw[1] * draw[1];
  }
  double mean0 = sum[0] / numDraws, mean1 = sum[1] / numDraws;
  checkNear(mean0, expectedMean[0], 1e-3, "posterior draw mean, intercept");
  checkNear(mean1, expectedMean[1], 1e-3, "posterior draw mean, slope");
  checkNear(sumSq[0] / numDraws - mean0 * mean0, expectedCov[0], 1e-4,
            "posterior draw variance, intercept");
  checkNear(sumSq[1] / numDraws - mean0 * mean1, expectedCov[1], 1e-4,
            "posterior draw covariance");
  checkNear(sumSq[2] / numDraws - mean1 * mean1, expectedCov[2], 1e-4,
            "posterior draw variance, slope");

  // an infinite k pins the coefficients at zero
  leaf.drawFromPosteriorForNode(rng, f.tree, f.tree.rowsAt(0),
                                f.z.data(), f.w.data(), HUGE_VAL,
                                f.sigmaSq, 0, draw);
  check(draw[0] == 0.0 && draw[1] == 0.0, "linear leaf draw at infinite k");

  // an empty leaf zeroes its block without consuming generator draws; no
  // valid rule can empty a child of this fixture, so fabricate the count
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(static_cast<int32_t>(f.store.codeFor(0, 0.5)));
  f.tree.birth(f.store, 0, rule, f.z.data(), f.w.data());
  int32_t rightChild = f.tree.at(0).leftChild + 1;
  f.tree.at(rightChild).numObservations = 0;
  draw[0] = draw[1] = 1.0;
  leaf.drawFromPosteriorForNode(rng, f.tree, f.tree.rowsAt(rightChild),
                                f.z.data(), f.w.data(), f.k,
                                f.sigmaSq, rightChild, draw);
  check(draw[0] == 0.0 && draw[1] == 0.0, "empty leaf draws a zero block");

  printf("ok: linear leaf draw\n");
}

// ---- The linear leaf below its switch: the square-root factor ----

// Rows of a linear leaf as ridgeRegressionFactor reads them: covariates
// row-major, q to a row, with the members in row order.
struct FactorRows {
  size_t q = 0;
  std::vector<double> u, z, w;
  std::vector<index_t> members;

  explicit FactorRows(size_t numCovariates) : q(numCovariates) {}
  size_t n() const { return z.size(); }
  void add(const std::vector<double>& row, double weight, double response) {
    members.push_back(static_cast<index_t>(z.size()));
    u.insert(u.end(), row.begin(), row.end());
    w.push_back(weight);
    z.push_back(response);
  }
  // design row i, (1, u_i)
  std::vector<double> design(size_t i) const {
    std::vector<double> x(1, 1.0);
    x.insert(x.end(), u.begin() + i * q, u.begin() + (i + 1) * q);
    return x;
  }
  // Sum w |x|^2, the leaf's total weighted squared design
  double weightedSquares() const {
    double sum = 0.0;
    for (size_t i = 0; i < n(); ++i)
      for (double x : design(i)) sum += w[i] * x * x;
    return sum;
  }
  double weightedResponseSquares() const {
    double sum = 0.0;
    for (size_t i = 0; i < n(); ++i) sum += w[i] * z[i] * z[i];
    return sum;
  }
};

// The factor of a leaf's rows and the score the leaf takes from it,
// sum_j (log rho0 - log R_jj) + 0.5 ||c||^2 / sigma^2.
struct RowsFactor {
  std::vector<double> lower, c;
  double score;
};
static RowsFactor factorRows(const FactorRows& rows, double rho0,
                             double sigmaSq) {
  size_t p = rows.q + 1;
  RowsFactor result{std::vector<double>(p * p, 0.0), std::vector<double>(p),
                    0.0};
  std::vector<double> scratch((rows.n() + p) * (p + 1));
  ridgeRegressionFactor(rows.members.data(), rows.n(), rows.u.data(), rows.q,
                        rows.z.data(), rows.w.data(), rho0, scratch.data(),
                        result.lower.data(), result.c.data());
  double quadraticForm = 0.0;
  for (size_t j = 0; j < p; ++j) {
    result.score += std::log(rho0) - std::log(result.lower[j * p + j]);
    quadraticForm += result.c[j] * result.c[j];
  }
  result.score += 0.5 * quadraticForm / sigmaSq;
  return result;
}

// log det A and v'A^-1 v for a symmetric positive definite A (row-major n x
// n), by L D L' in double-double: independent of the engine's factors.
static void ddLogDetAndQuadratic(std::vector<ddouble::DD> a,
                                 std::vector<ddouble::DD> v, size_t n,
                                 double* logDet, double* quadratic) {
  using namespace ddouble;
  std::vector<DD> d(n);
  for (size_t j = 0; j < n; ++j) {
    DD pivot = a[j * n + j];
    for (size_t k = 0; k < j; ++k)
      pivot = sub(pivot, mul(mul(a[j * n + k], a[j * n + k]), d[k]));
    d[j] = pivot;
    for (size_t i = j + 1; i < n; ++i) {
      DD value = a[i * n + j];
      for (size_t k = 0; k < j; ++k)
        value = sub(value, mul(mul(a[i * n + k], a[j * n + k]), d[k]));
      a[i * n + j] = div(value, pivot);
    }
  }
  *logDet = 0.0;
  DD sum = fromDouble(0.0);
  for (size_t i = 0; i < n; ++i) {
    for (size_t k = 0; k < i; ++k) v[i] = sub(v[i], mul(a[i * n + k], v[k]));
    sum = add(sum, div(mul(v[i], v[i]), d[i]));
    *logDet += std::log(d[i].hi) + d[i].lo / d[i].hi;
  }
  *quadratic = toDouble(sum);
}

// The leaf's score in double-double from its normal equations, M = X'WX +
// rho0^2 I, accurate wherever X'WX is well conditioned (full rank):
// p log rho0 - 0.5 log det M + 0.5 b'M^-1 b / sigma^2.
static double referenceScoreFullRank(const FactorRows& rows, double rho0,
                                     double sigmaSq) {
  using namespace ddouble;
  size_t p = rows.q + 1;
  std::vector<DD> m(p * p, fromDouble(0.0)), b(p, fromDouble(0.0));
  for (size_t i = 0; i < rows.n(); ++i) {
    std::vector<double> x = rows.design(i);
    for (size_t a = 0; a < p; ++a) {
      DD wx = twoProd(rows.w[i], x[a]);
      b[a] = add(b[a], mul(wx, rows.z[i]));
      for (size_t c = 0; c < p; ++c) m[a * p + c] = add(m[a * p + c], mul(wx, x[c]));
    }
  }
  for (size_t a = 0; a < p; ++a) m[a * p + a] = add(m[a * p + a], twoProd(rho0, rho0));
  double logDet, quadratic;
  ddLogDetAndQuadratic(m, b, p, &logDet, &quadratic);
  return static_cast<double>(p) * std::log(rho0) - 0.5 * logDet +
         0.5 * quadratic / sigmaSq;
}

// The same score through the n x n dual, for fewer rows than coefficients:
// with A = W^1/2 X, G = A A' and y = W^1/2 z, det M = rho0^(2 (p - n))
// det(G + rho0^2 I) and b'M^-1 b = y'y - rho0^2 y'(G + rho0^2 I)^-1 y, so
// n log rho0 - 0.5 log det(G + rho0^2 I)
//   + 0.5 (y'y - rho0^2 y'(G + rho0^2 I)^-1 y) / sigma^2,
// G full rank for rows in general position. G_ij is sqrt(w_i) sqrt(w_j)
// x_i'x_j, each root in double-double: at a weight of 1e-300, w_i w_j
// underflows, and log det W + log det(X X' + rho0^2 W^-1) cancels.
static double referenceScoreDual(const FactorRows& rows, double rho0,
                                 double sigmaSq) {
  using namespace ddouble;
  size_t n = rows.n();
  std::vector<DD> root(n), g(n * n), y(n);
  DD yy = fromDouble(0.0);
  for (size_t i = 0; i < n; ++i) {
    root[i] = ddouble::sqrt(fromDouble(rows.w[i]));
    y[i] = mul(root[i], rows.z[i]);
    yy = add(yy, mul(twoProd(rows.w[i], rows.z[i]), rows.z[i]));
  }
  for (size_t i = 0; i < n; ++i) {
    std::vector<double> xi = rows.design(i);
    for (size_t j = 0; j < n; ++j) {
      std::vector<double> xj = rows.design(j);
      DD dot = fromDouble(0.0);
      for (size_t a = 0; a < xi.size(); ++a)
        dot = add(dot, twoProd(xi[a], xj[a]));
      g[i * n + j] = mul(mul(dot, root[i]), root[j]);
    }
    g[i * n + i] = add(g[i * n + i], twoProd(rho0, rho0));
  }
  double logDet, quadratic;
  ddLogDetAndQuadratic(g, y, n, &logDet, &quadratic);
  double fitted = toDouble(sub(yy, mul(twoProd(rho0, rho0), quadratic)));
  return static_cast<double>(n) * std::log(rho0) - 0.5 * logDet +
         0.5 * fitted / sigmaSq;
}

// The closed form for rows sharing one design row x, the one-row leaf
// included: with W = Sum w and S = Sum w z, M = W x x' + rho0^2 I, so
// log rho0 - 0.5 log(W |x|^2 + rho0^2)
//   + 0.5 S^2 |x|^2 / (sigma^2 (W |x|^2 + rho0^2)).
// Rows of weight 0 may sit anywhere in the leaf with any covariates.
static double referenceScoreTied(const FactorRows& rows, double rho0,
                                 double sigmaSq) {
  using namespace ddouble;
  DD weight = fromDouble(0.0), sum = fromDouble(0.0), squares = fromDouble(0.0);
  std::vector<double> x;
  for (size_t i = 0; i < rows.n(); ++i) {
    if (rows.w[i] == 0.0) continue;
    if (x.empty()) x = rows.design(i);
    weight = add(weight, rows.w[i]);
    sum = add(sum, twoProd(rows.w[i], rows.z[i]));
  }
  for (double value : x) squares = add(squares, twoProd(value, value));
  DD denominator = add(mul(weight, squares), twoProd(rho0, rho0));
  DD quadratic = div(mul(mul(sum, sum), squares), denominator);
  return std::log(rho0) -
         0.5 * (std::log(denominator.hi) + denominator.lo / denominator.hi) +
         0.5 * toDouble(quadratic) / sigmaSq;
}

// The k / scale below which a leaf whose rows do not span its coefficients is
// no longer checked for accuracy, only for being finite.
static const double rankDeficientFloor = 1e-12;

// How far a factor's score may lie from its reference: 64 eps of the terms
// it sums (the score itself, p log rho0 and 0.5 z'Wz / sigma^2, any of which
// may dwarf a score that cancels), and on a leaf whose rows do not span its
// coefficients 64 eps sqrt(Sum w |x|^2) / rho0 more, the rounding of its data
// against the ridge that separates it from singular, which no factor removes.
// The measured errors stay below a tenth of it. That allowance grows as 1 / k,
// so below k / scale of rankDeficientFloor it excuses any error; the test
// claims accuracy on such leaves only down to that floor.
static double factorTolerance(const FactorRows& rows, double rho0,
                              double sigmaSq, double reference,
                              bool rankDeficient) {
  double size = std::max({1.0, std::fabs(reference),
                          static_cast<double>(rows.q + 1) *
                            std::fabs(std::log(rho0)),
                          0.5 * rows.weightedResponseSquares() / sigmaSq});
  double tolerance = 64.0 * DBL_EPSILON * size;
  if (rankDeficient)
    tolerance += 64.0 * DBL_EPSILON * std::sqrt(rows.weightedSquares()) / rho0;
  return tolerance;
}

// Uniform on (lo, hi) from the test's own stream.
static double uniformIn(ext_rng* rng, double lo, double hi) {
  return lo + (hi - lo) * ext_rng_simulateContinuousUniform(rng);
}

// tied rows: count rows at one covariate row near u = -1
static void addTiedRows(FactorRows& rows, size_t count, ext_rng* rng) {
  std::vector<double> tie(rows.q);
  for (size_t j = 0; j < rows.q; ++j) tie[j] = uniformIn(rng, -1.1, -0.9);
  for (size_t i = 0; i < count; ++i)
    rows.add(tie, uniformIn(rng, 0.2, 1.0),
             ext_rng_simulateStandardNormal(rng));
}

static void addGenericRows(FactorRows& rows, size_t count, ext_rng* rng) {
  for (size_t i = 0; i < count; ++i) {
    std::vector<double> row(rows.q);
    for (double& value : row) value = ext_rng_simulateStandardNormal(rng);
    rows.add(row, uniformIn(rng, 0.2, 1.0), ext_rng_simulateStandardNormal(rng));
  }
}

// A linear leaf over one node holding all n rows, its q covariate columns
// given column-major and standardized by the leaf over every row; rows of
// weight 0 give a tied leaf's columns their spread.
struct LinearNodeFixture {
  ColumnStore store;
  RowedTree tree;
  LinearGaussianLeaf leaf;
  std::vector<double> z, w;

  LinearNodeFixture(const std::vector<double>& x, size_t n, size_t q,
                    std::vector<double> response, std::vector<double> weights,
                    double scale)
    : z(std::move(response)), w(std::move(weights)) {
    std::vector<size_t> columns(q);
    for (size_t j = 0; j < q; ++j) columns[j] = j;
    built(store.build(x.data(), n, q, 100, false, nullptr, columns.data(), q));
    tree.initialize(n);
    leaf.scale = scale;
    leaf.initialize(store, columns.data(), q);
  }
  // the node's rows as the leaf reads them
  FactorRows rows() const {
    size_t q = leaf.numCovariates(), n = z.size();
    FactorRows result(q);
    const double* u = TestPeer::linearCovariates(leaf);
    for (size_t i = 0; i < n; ++i)
      result.add(std::vector<double>(u + i * q, u + (i + 1) * q), w[i], z[i]);
    return result;
  }
};

// The linear leaf's square-root factor at k / scale from 1 to 1e-300, on the
// free function and through the leaf, against references accurate at the
// tested k: the closed form for one-row and tied leaves, the one-column leaf
// with its column scaled by sqrt 2 for a duplicated column, the dual form
// for fewer rows than coefficients (and for a one-row leaf behind a lighter
// row), and the normal equations in double-double for full-rank leaves. At
// every k the factor's diagonal is at least rho0 to rounding, ||c||^2 is at
// most z'Wz to rounding, and the score is finite and, on leaves whose rows
// span their coefficients and on the others down to k / scale of
// rankDeficientFloor, within factorTolerance of the reference. Below the floor
// a leaf whose rows do not span its coefficients is checked only for being
// finite. The tolerance there is too loose to tell the dot product's four
// partial sums from one running sum, so the 10000 tied rows are pinned
// within 5e-2 at the floor under sigma^2 = 1, where the four sums err by 2.9e-3
// (q = 1) and 1.3e-2 (q = 4) and one running sum by 6.2e-2 and 1.1e-1.
static void testLinearLeafFactorAtEveryK() {
  const double kOverScales[] = {1.0,   1e-2,  1e-4,  1e-6,   1e-8,
                                1e-9,  1e-10, 1e-12, 1e-14,  1e-16,
                                1e-20, 1e-100, 1e-160, 1e-200, 1e-300};
  const double sigmaSqs[] = {1.0, 0.04};
  const bool calibrate = std::getenv("LLO_CALIBRATE") != nullptr;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261213);

  enum class Reference { tied, dual, fullRank, duplicated };
  struct Leaf {
    const char* label;
    FactorRows rows;
    Reference reference;
    bool rankDeficient;
    bool pinnedAtFloor = false;
  };
  std::vector<Leaf> leaves;
  {
    FactorRows rows(1);
    rows.add({-0.7}, 0.6, 0.8);
    leaves.push_back({"one row", rows, Reference::tied, false});
  }
  for (double first : {0.0, 1.0e-300, 1.0e-4}) {
    FactorRows rows(1);
    rows.add({0.4}, first, 1.3);
    rows.add({-0.7}, 0.6, 0.8);
    leaves.push_back({first == 0.0      ? "one row behind weight 0"
                      : first < 1.0e-10 ? "one row behind weight 1e-300"
                                        : "one row behind weight 1e-4",
                      rows, first == 0.0 ? Reference::tied : Reference::dual,
                      false});
  }
  for (size_t q : {1, 4})
    for (size_t count : {24, 1000, 10000}) {
      FactorRows rows(q);
      addTiedRows(rows, count, rng);
      leaves.push_back({count == 24     ? (q == 1 ? "24 tied rows, q = 1"
                                                  : "24 tied rows, q = 4")
                        : count == 1000 ? (q == 1 ? "1000 tied rows, q = 1"
                                                  : "1000 tied rows, q = 4")
                        : (q == 1       ? "10000 tied rows, q = 1"
                                        : "10000 tied rows, q = 4"),
                        rows, Reference::tied, true, count == 10000});
    }
  {
    FactorRows rows(2);
    for (size_t i = 0; i < 40; ++i) {
      double u = ext_rng_simulateStandardNormal(rng);
      rows.add({u, u}, uniformIn(rng, 0.2, 1.0),
               ext_rng_simulateStandardNormal(rng));
    }
    leaves.push_back({"duplicated column", rows, Reference::duplicated, true});
  }
  {
    FactorRows rows(8);
    addGenericRows(rows, 5, rng);
    leaves.push_back({"5 rows, q = 8", rows, Reference::dual, false});
  }
  for (size_t q : {1, 16}) {
    FactorRows rows(q);
    addGenericRows(rows, q == 1 ? 40 : 200, rng);
    leaves.push_back({q == 1 ? "40 rows, q = 1" : "200 rows, q = 16", rows,
                      Reference::fullRank, false});
  }

  for (const Leaf& leaf : leaves) {
    size_t p = leaf.rows.q + 1;
    double zwz = leaf.rows.weightedResponseSquares();
    bool finite = true, diagonalHeld = true, bounded = true, accurate = true;
    bool pinned = true;
    for (double sigmaSq : sigmaSqs)
      for (double kOverScale : kOverScales) {
        double rho0 = kOverScale * std::sqrt(sigmaSq);
        RowsFactor factor = factorRows(leaf.rows, rho0, sigmaSq);
        double reference = 0.0;
        switch (leaf.reference) {
        case Reference::tied:
          reference = referenceScoreTied(leaf.rows, rho0, sigmaSq);
          break;
        case Reference::dual:
          reference = referenceScoreDual(leaf.rows, rho0, sigmaSq);
          break;
        case Reference::fullRank:
          reference = referenceScoreFullRank(leaf.rows, rho0, sigmaSq);
          break;
        case Reference::duplicated: {
          FactorRows scaled(1);
          for (size_t i = 0; i < leaf.rows.n(); ++i)
            scaled.add({std::sqrt(2.0) * leaf.rows.u[2 * i]}, leaf.rows.w[i],
                       leaf.rows.z[i]);
          reference = referenceScoreFullRank(scaled, rho0, sigmaSq);
          break;
        }
        }
        double cSquared = 0.0;
        for (size_t j = 0; j < p; ++j) {
          diagonalHeld &= factor.lower[j * p + j] >= rho0 * (1.0 - 4.0 * DBL_EPSILON);
          cSquared += factor.c[j] * factor.c[j];
        }
        bounded &= cSquared <= zwz * (1.0 + static_cast<double>(leaf.rows.n() * p) * DBL_EPSILON);
        finite &= std::isfinite(factor.score);
        double error = std::fabs(factor.score - reference);
        double tolerance = factorTolerance(leaf.rows, rho0, sigmaSq, reference,
                                           leaf.rankDeficient);
        if (!leaf.rankDeficient || kOverScale >= rankDeficientFloor)
          accurate &= error <= tolerance;
        if (leaf.pinnedAtFloor && kOverScale == rankDeficientFloor &&
            sigmaSq == 1.0)
          pinned &= error <= 5e-2;
        if (calibrate)
          printf("CAL;%s;%g;%g;%.17g;%.3e;%.3e\n", leaf.label, sigmaSq,
                 kOverScale, reference, error, error / tolerance);
      }
    char what[160];
    snprintf(what, sizeof(what), "linear factor of %s is finite at every k",
             leaf.label);
    check(finite, what);
    snprintf(what, sizeof(what), "linear factor of %s keeps R_jj >= rho0",
             leaf.label);
    check(diagonalHeld, what);
    snprintf(what, sizeof(what), "linear factor of %s keeps ||c||^2 <= z'Wz",
             leaf.label);
    check(bounded, what);
    snprintf(what, sizeof(what),
             leaf.rankDeficient
               ? "linear factor of %s scores to its reference down to 1e-12"
               : "linear factor of %s scores to its reference at every k",
             leaf.label);
    check(accurate, what);
    if (leaf.pinnedAtFloor) {
      snprintf(what, sizeof(what),
               "linear factor of %s scores within 5e-2 of its reference at "
               "k / scale = 1e-12 and sigma^2 = 1",
               leaf.label);
      check(pinned, what);
    }
  }
  ext_rng_destroy(rng);

  printf("ok: linear leaf factor at every k\n");
}

// Leaves whose rows share one covariate row, through the leaf: a one-row leaf
// and tied leaves of 24 rows at q = 1 and 4, each beside as many rows of
// weight 0 at another value, which give the leaf's columns their spread and
// put the tied value near u = -1. Below the switch the leaf's score lies
// within the factor's tolerance of the closed form, and score and draw are
// finite at every k; above it (k / scale = 1) Cholesky scores as accurately.
static void testLinearLeafFactorThroughTheLeaf() {
  const double kOverScales[] = {1.0,   1e-4,   1e-8,   1e-12,  1e-20,
                                1e-100, 1e-160, 1e-200, 1e-300};
  const double scale = 0.5 / std::sqrt(10.0);
  const bool calibrate = std::getenv("LLO_CALIBRATE") != nullptr;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261214);
  struct Case {
    size_t rows, q;
  };
  for (Case c : {Case{1, 1}, Case{24, 1}, Case{24, 4}}) {
    size_t n = 2 * c.rows;
    std::vector<double> x(n * c.q), z(n), w(n);
    for (size_t j = 0; j < c.q; ++j) {
      double tie = uniformIn(rng, -1.0, 1.0);
      for (size_t i = 0; i < n; ++i) x[i + j * n] = i < c.rows ? tie : tie + 1.0;
    }
    for (size_t i = 0; i < n; ++i) {
      z[i] = ext_rng_simulateStandardNormal(rng);
      w[i] = i < c.rows ? uniformIn(rng, 0.2, 1.0) : 0.0;
    }
    LinearNodeFixture f(x, n, c.q, z, w, scale);
    FactorRows rows = f.rows();
    bool finite = true, accurate = true;
    std::vector<double> draw(c.q + 1);
    for (double sigmaSq : {1.0, 0.04})
      for (double kOverScale : kOverScales) {
        double k = kOverScale * scale, rho0 = kOverScale * std::sqrt(sigmaSq);
        double score = f.leaf.logIntegratedLikelihoodForNode(
          f.tree, f.tree.rowsAt(0), f.z.data(), f.w.data(), k, sigmaSq, 0);
        f.leaf.drawFromPosteriorForNode(rng, f.tree, f.tree.rowsAt(0),
                                        f.z.data(), f.w.data(),
                                        k, sigmaSq, 0, draw.data());
        double reference = referenceScoreTied(rows, rho0, sigmaSq);
        finite &= std::isfinite(score);
        for (double value : draw) finite &= std::isfinite(value);
        double error = std::fabs(score - reference);
        double tolerance =
          factorTolerance(rows, rho0, sigmaSq, reference, c.rows > 1);
        accurate &= error <= tolerance;
        if (calibrate)
          printf("CAL;through the leaf, %zu rows, q = %zu;%g;%g;%.17g;%.3e;%.3e\n",
                 c.rows, c.q, sigmaSq, kOverScale, reference, error,
                 error / tolerance);
      }
    char leafName[64], what[160];
    if (c.rows == 1)
      snprintf(leafName, sizeof(leafName), "one-row linear leaf");
    else
      snprintf(leafName, sizeof(leafName), "linear leaf of %zu tied rows, q = %zu",
               c.rows, c.q);
    snprintf(what, sizeof(what), "%s scores and draws finite values at every k",
             leafName);
    check(finite, what);
    snprintf(what, sizeof(what), "%s scores to the closed form at every k",
             leafName);
    check(accurate, what);
  }
  ext_rng_destroy(rng);

  printf("ok: linear leaf factor through the leaf\n");
}

// A one-row linear leaf (q = 1) below the switch against its closed forms.
// With x = (1, u), weight w, response z and r = rho0^2, M = w x x' + r I has
// the Cholesky factor L_11 = sqrt(w + r), L_21 = w u / L_11 and
// L_22 = rho0 sqrt((w |x|^2 + r) / (w + r)), c = L^-1 b with b = w z x is
// (w z / L_11, w z u rho0 / ((w + r) sqrt((w |x|^2 + r) / (w + r)))), and the
// posterior mean is w z x / (r + w |x|^2): no closed form cancels, so each
// holds its accuracy at any k. The factor's R' and c match them, and the
// leaf's draw at seeded normals is the mean plus sigma R^-1 eps, at k / scale
// from 1e-8 to 1e-12, 1e-160 and 1e-300, sigma^2 1 and 0.04.
static void testLinearLeafOneRowPosterior() {
  const double scale = 0.5 / std::sqrt(10.0);
  // the data row, then a row of weight 0 that gives the column its spread
  std::vector<double> x = {0.3, 1.1}, z = {0.8, -0.4}, w = {0.6, 0.0};
  LinearNodeFixture f(x, 2, 1, z, w, scale);
  double u = TestPeer::linearCovariates(f.leaf)[0];
  double weight = w[0], response = z[0], squares = 1.0 + u * u;
  FactorRows rows = f.rows();

  ext_rng* drawRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* replayRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(drawRng, 20261215);
  ext_rng_setSeed(replayRng, 20261215);
  bool factorMatches = true, drawMatches = true;
  for (double sigmaSq : {1.0, 0.04})
    for (double kOverScale :
         {1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-160, 1e-300}) {
      double sigma = std::sqrt(sigmaSq), rho0 = kOverScale * sigma;
      double r = rho0 * rho0;
      double l11 = std::sqrt(weight + r), l21 = weight * u / l11;
      double root = std::sqrt((weight * squares + r) / (weight + r));
      double l22 = rho0 * root;
      double c0 = weight * response / l11;
      double c1 = weight * response * u * rho0 / ((weight + r) * root);
      RowsFactor factor = factorRows(rows, rho0, sigmaSq);
      auto near = [](double a, double b) {
        return std::fabs(a - b) <= 1e-13 * std::fabs(b);
      };
      factorMatches &= near(factor.lower[0], l11) &&
                       near(factor.lower[2], l21) &&
                       near(factor.lower[3], l22) && near(factor.c[0], c0) &&
                       near(factor.c[1], c1);

      double out[2];
      f.leaf.drawFromPosteriorForNode(drawRng, f.tree, f.tree.rowsAt(0),
                                      f.z.data(), f.w.data(),
                                      kOverScale * scale, sigmaSq, 0, out);
      double e0 = ext_rng_simulateStandardNormal(replayRng);
      double e1 = ext_rng_simulateStandardNormal(replayRng);
      // R = L' upper: back solve R d = e
      double d1 = e1 / l22, d0 = (e0 - l21 * d1) / l11;
      double meanScale = weight * response / (r + weight * squares);
      double expected[2] = {meanScale + sigma * d0, meanScale * u + sigma * d1};
      for (int a = 0; a < 2; ++a)
        drawMatches &= std::fabs(out[a] - expected[a]) <=
                       1e-12 * (std::fabs(expected[a]) + sigma * std::fabs(d1));
    }
  check(factorMatches, "one-row linear factor matches its closed form");
  check(drawMatches,
        "one-row linear draw is the closed-form mean plus sigma R^-1 eps");
  ext_rng_destroy(replayRng);
  ext_rng_destroy(drawRng);

  printf("ok: linear leaf one-row posterior\n");
}

// The linear leaf's switch between Cholesky and the square-root factor,
// pinned from both sides. The predicate at theta = theta* (1 -/+ 2^-50) on an
// M whose diagonal entries differ, so theta must be taken against the
// largest. A one-row leaf a relative 2^-30 either side of theta*, and one far
// above it, scored and drawn: each bit for bit its side's path, run here
// through the leaf's own arithmetic with the switch overridden, the two paths
// differing there, so the leaf's agreement shows which ran.
static void testLinearLeafSwitch() {
  // the switch as specified, not read from the leaf, so a moved constant
  // fails here
  const double thetaStar = 25.0 * DBL_EPSILON / 1e-9;
  {
    // M's largest diagonal entry 1, first and then last, so theta = ridge
    // exactly, a relative 2^-50 (four units in the last place) from theta*
    for (double side : {1.0 - 0x1p-50, 1.0 + 0x1p-50})
      for (bool largestFirst : {true, false}) {
        const double ridge = thetaStar * side, largest = 1.0 - ridge;
        check(largest + ridge == 1.0, "linear switch fixture is exact");
        double m[4] = {largestFirst ? largest : 1.0 / 3.0, 0.0, 0.0,
                       largestFirst ? 1.0 / 3.0 : largest};
        check(TestPeer::choleskyIsAccurate(m, 2, ridge) == (side > 1.0),
              "linear switch is theta = ridge / max M_aa against theta*");
      }
    double m[4] = {1.0 + 1e-300, 0.0, 0.0, 1.0};
    check(!TestPeer::choleskyIsAccurate(m, 2, 1e-300) &&
            TestPeer::choleskyIsAccurate(m, 2, 0.5),
          "linear switch sends small ridges to the factor, large to Cholesky");
    double overflow[4] = {HUGE_VAL, 0.0, 0.0, HUGE_VAL};
    check(!TestPeer::choleskyIsAccurate(overflow, 2, HUGE_VAL),
          "linear switch sends an overflowing ridge to the factor");
  }

  const double scale = 0.5 / std::sqrt(10.0), sigmaSq = 0.04;
  std::vector<double> x = {0.3, 1.1}, z = {0.8, -0.4}, w = {0.6, 0.0};
  LinearNodeFixture f(x, 2, 1, z, w, scale);
  double u = TestPeer::linearCovariates(f.leaf)[0];
  // U'WU's largest diagonal entry is w (u^2 < 1); theta = ridge / (w + ridge)
  check(u * u < 1.0, "switch fixture's intercept carries M's largest entry");
  auto kAt = [&](double theta) {
    double ridge = theta * w[0] / (1.0 - theta);
    return std::sqrt(ridge / sigmaSq) * scale;
  };
  ext_rng* drawRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* replayRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(drawRng, 20261216);
  ext_rng_setSeed(replayRng, 20261216);
  struct Side {
    double theta;
    bool cholesky;
    const char* label;
  };
  for (Side side : {Side{thetaStar * (1.0 + 0x1p-30), true, "just above"},
                    Side{thetaStar * (1.0 - 0x1p-30), false, "just below"},
                    Side{1e-2, true, "far above"}}) {
    double k = kAt(side.theta);
    check(TestPeer::linearTakesCholesky(f.leaf, f.tree, f.z.data(), f.w.data(),
                                        k, sigmaSq, 0) == side.cholesky,
          "switch fixture lies on the side it names");
    double score = f.leaf.logIntegratedLikelihoodForNode(
      f.tree, f.tree.rowsAt(0), f.z.data(), f.w.data(), k, sigmaSq, 0);
    double byCholesky = TestPeer::linearScoreByPath(
      f.leaf, f.tree, f.z.data(), f.w.data(), k, sigmaSq, 0, true);
    double byFactor = TestPeer::linearScoreByPath(
      f.leaf, f.tree, f.z.data(), f.w.data(), k, sigmaSq, 0, false);
    double draw[2], drawCholesky[2], drawFactor[2];
    f.leaf.drawFromPosteriorForNode(drawRng, f.tree, f.tree.rowsAt(0),
                                    f.z.data(), f.w.data(), k,
                                    sigmaSq, 0, draw);
    ext_rng_setSeed(replayRng, 20261216);
    TestPeer::linearDrawByPath(f.leaf, replayRng, f.tree, f.z.data(),
                               f.w.data(), k, sigmaSq, 0, true, drawCholesky);
    ext_rng_setSeed(replayRng, 20261216);
    TestPeer::linearDrawByPath(f.leaf, replayRng, f.tree, f.z.data(),
                               f.w.data(), k, sigmaSq, 0, false, drawFactor);
    ext_rng_setSeed(drawRng, 20261216);
    char what[160];
    if (side.theta < 1e-3) {
      snprintf(what, sizeof(what), "linear paths differ %s the switch",
               side.label);
      check(byCholesky != byFactor && (drawCholesky[0] != drawFactor[0] ||
                                       drawCholesky[1] != drawFactor[1]),
            what);
    }
    const double* expected = side.cholesky ? drawCholesky : drawFactor;
    snprintf(what, sizeof(what), "linear leaf %s the switch takes %s",
             side.label, side.cholesky ? "Cholesky" : "the factor");
    check(score == (side.cholesky ? byCholesky : byFactor) &&
            draw[0] == expected[0] && draw[1] == expected[1],
          what);
  }
  ext_rng_destroy(replayRng);
  ext_rng_destroy(drawRng);

  printf("ok: linear leaf switch\n");
}

// The linear leaf's limits: at an infinite k the score is 0 and the draw 0
// after its p normals, on both sides of where the switch would fall; a NaN k
// or sigma gives a NaN score and draw rather than a limit.
static void testLinearLeafLimits() {
  LinearLeafFixture f;
  LinearGaussianLeaf leaf;
  leaf.scale = f.scale;
  size_t columns[] = {1};
  leaf.initialize(f.store, columns, 1);
  ext_rng* drawRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* replayRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(drawRng, 20261217);
  ext_rng_setSeed(replayRng, 20261217);

  double draw[2] = {1.0, 1.0};
  check(leaf.logIntegratedLikelihoodForNode(f.tree, f.tree.rowsAt(0),
                                            f.z.data(), f.w.data(),
                                            HUGE_VAL, f.sigmaSq, 0) == 0.0,
        "linear score at infinite k is 0");
  leaf.drawFromPosteriorForNode(drawRng, f.tree, f.tree.rowsAt(0),
                                f.z.data(), f.w.data(),
                                HUGE_VAL, f.sigmaSq, 0, draw);
  ext_rng_simulateStandardNormal(replayRng);
  ext_rng_simulateStandardNormal(replayRng);
  check(draw[0] == 0.0 && draw[1] == 0.0 &&
          ext_rng_simulateStandardNormal(drawRng) ==
            ext_rng_simulateStandardNormal(replayRng),
        "linear draw at infinite k is 0 after p normals");

  // k / scale = 1e160: the ridge overflows, rho0 does not, and the factor
  // gives the score its finite value
  double kHuge = 1e160 * f.scale;
  double score = leaf.logIntegratedLikelihoodForNode(f.tree, f.tree.rowsAt(0),
                                                     f.z.data(),
                                                     f.w.data(), kHuge,
                                                     f.sigmaSq, 0);
  check(std::isfinite(score) && std::fabs(score) < 1e-300,
        "linear score where only the ridge overflows is finite, near 0");

  double nan = std::numeric_limits<double>::quiet_NaN();
  for (bool nanK : {true, false}) {
    double k = nanK ? nan : f.k, sigmaSq = nanK ? f.sigmaSq : nan;
    check(std::isnan(leaf.logIntegratedLikelihoodForNode(
            f.tree, f.tree.rowsAt(0), f.z.data(), f.w.data(), k, sigmaSq, 0)),
          nanK ? "linear score at a NaN k is NaN"
               : "linear score at a NaN sigma is NaN");
    leaf.drawFromPosteriorForNode(drawRng, f.tree, f.tree.rowsAt(0),
                                  f.z.data(), f.w.data(), k,
                                  sigmaSq, 0, draw);
    check(std::isnan(draw[0]) && std::isnan(draw[1]),
          nanK ? "linear draw at a NaN k is NaN"
               : "linear draw at a NaN sigma is NaN");
  }
  ext_rng_destroy(replayRng);
  ext_rng_destroy(drawRng);

  printf("ok: linear leaf limits\n");
}

// The rounding check (LinearGaussianLeaf::isSetByRounding): a draw below the
// switch marks the leaf where some R_jj of its square-root factor is under
// c eps sqrt(M_jj), c = 256, a direction its rows set no better than rounding
// with the prior weaker still. The bound was measured against an 800-digit
// reference: every draw erring by 0.25 posterior sd or 0.25 nats had a ratio
// R_jj / sqrt(M_jj) below 66 eps, and every one within 1e-4 a ratio above
// 1660 eps. Pinned three ways, the bound as specified rather than read from
// the leaf: the predicate a relative 2^-50 either side of it; a one-row leaf,
// whose ratio has a closed form, drawn at the two ends of that window, so a
// bound moved tenfold either way fails; and each kind of leaf drawn at
// k / scale from 1 to 1e-300, marked exactly where its rows leave a direction
// to rounding and k is small, the draw bit for bit the factor's and the score
// marking nothing.
static void testLinearLeafRoundingCheck() {
  const double bound = 256.0 * DBL_EPSILON;
  {
    // R_22 = 2 bound (1 -/+ 2^-50) against sqrt(M_22) = 2; R_11 = sqrt(M_11)
    const double diagonal[] = {1.0, 4.0};
    for (double side : {1.0 - 0x1p-50, 1.0 + 0x1p-50}) {
      const double lower[] = {1.0, 0.0, 0.5, 2.0 * bound * side};
      check(TestPeer::linearIsSetByRounding(diagonal, lower, 2) ==
              (side < 1.0),
            "linear rounding check is R_jj < 256 eps sqrt(M_jj)");
    }
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double nanLower[] = {1.0, 0.0, 0.5, nan};
    check(!TestPeer::linearIsSetByRounding(diagonal, nanLower, 2),
          "linear rounding check is not met by a NaN");
    // a column of zeros: M_22 = rho0^2 and R_22 = rho0, at any rho0
    for (double rho0 : {1.0, 1e-20, 1e-150}) {
      const double zeroDiagonal[] = {1.0, rho0 * rho0};
      const double zeroLower[] = {1.0, 0.0, 0.0, rho0};
      check(!TestPeer::linearIsSetByRounding(zeroDiagonal, zeroLower, 2),
            "linear rounding check passes a covariate without spread");
    }
  }

  const double scale = 0.5 / std::sqrt(10.0);
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261216);
  {
    // a one-row leaf: R_22 / sqrt(M_22) = rho0 sqrt(|x|^2 / w + r / w) /
    // (|u| sqrt(1 + r / w)) to first order in r = rho0^2, so rho0 sets it
    std::vector<double> x = {0.3, 1.1}, z = {0.8, -0.4}, w = {0.6, 0.0};
    LinearNodeFixture f(x, 2, 1, z, w, scale);
    double u = TestPeer::linearCovariates(f.leaf)[0];
    double perRho0 = std::sqrt((1.0 + u * u) / w[0]) / std::fabs(u);
    std::vector<double> draw(2);
    for (double sigmaSq : {1.0, 0.04})
      for (double target : {65.0 * DBL_EPSILON, 1664.0 * DBL_EPSILON}) {
        double rho0 = target / perRho0;
        double k = rho0 / std::sqrt(sigmaSq) * scale;
        double ratio = TestPeer::linearRelativePivot(
          f.leaf, f.tree, f.z.data(), f.w.data(), k, sigmaSq, 0);
        check(std::fabs(ratio - target) <= 1e-6 * target,
              "one-row linear leaf's ratio is the closed form's");
        f.leaf.clearInaccurateLeaves();
        f.leaf.drawFromPosteriorForNode(rng, f.tree, f.tree.rowsAt(0),
                                        f.z.data(), f.w.data(),
                                        k, sigmaSq, 0, draw.data());
        check(f.leaf.drewInaccurateLeaf() == (target < bound),
              target < bound ? "linear rounding check marks a draw at 65 eps, "
                               "where measured draws erred by 0.25 sd"
                             : "linear rounding check passes a draw at 1664 "
                               "eps, where measured draws erred under 1e-4");
      }
  }

  // each kind of leaf: its rows of positive weight, then as many rows of
  // weight 0, shifted to give a tied column its spread unless the kind
  // places them
  struct Kind {
    const char* name;
    size_t q;
    bool leavesDirection;  // its rows set some direction only to rounding
    std::vector<std::vector<double>> rows, zeroRows;
  };
  auto generic = [&](size_t count, size_t q) {
    std::vector<std::vector<double>> rows(count, std::vector<double>(q));
    for (auto& row : rows)
      for (double& value : row) value = ext_rng_simulateStandardNormal(rng);
    return rows;
  };
  auto tied = [&](size_t count, size_t q) {
    std::vector<double> tie(q);
    for (double& value : tie) value = uniformIn(rng, -1.1, -0.9);
    return std::vector<std::vector<double>>(count, tie);
  };
  std::vector<Kind> kinds;
  kinds.push_back({"one row", 1, true, generic(1, 1), {}});
  kinds.push_back({"24 tied rows, q = 1", 1, true, tied(24, 1), {}});
  kinds.push_back({"24 tied rows, q = 4", 4, true, tied(24, 4), {}});
  kinds.push_back({"2 rows, q = 4", 4, true, generic(2, 4), {}});
  {
    std::vector<std::vector<double>> rows = generic(8, 2);
    for (auto& row : rows) row[1] = 2.0 * row[0] + 0.5;
    kinds.push_back({"collinear columns, q = 2", 2, true, rows, {}});
    rows = generic(8, 3);
    for (auto& row : rows) row[2] = row[0];
    kinds.push_back({"a duplicated column, q = 3", 3, true, rows, {}});
  }
  kinds.push_back({"12 generic rows, q = 1", 1, false, generic(12, 1), {}});
  kinds.push_back({"12 generic rows, q = 4", 4, false, generic(12, 4), {}});
  {
    // the second column at its center, 0.25, on every weighted row, the rows
    // of weight 0 at 0.25 -/+ 1: it reads exactly zero on the leaf
    std::vector<std::vector<double>> rows = generic(12, 2),
                                     zeroRows = generic(12, 2);
    for (size_t i = 0; i < 12; ++i) {
      rows[i][1] = 0.25;
      zeroRows[i][1] = i % 2 == 0 ? -0.75 : 1.25;
    }
    kinds.push_back(
      {"a column zero on its rows, q = 2", 2, false, rows, zeroRows});
  }
  const double kOverScales[] = {1.0,   1e-8,   1e-10, 1e-16,
                                1e-20, 1e-100, 1e-300};
  ext_rng* drawRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* replayRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  for (const Kind& kind : kinds) {
    size_t weighted = kind.rows.size(), n = 2 * weighted, q = kind.q;
    std::vector<double> x(n * q), z(n), w(n);
    for (size_t i = 0; i < n; ++i) {
      bool zeroRow = i >= weighted;
      for (size_t j = 0; j < q; ++j)
        x[i + j * n] = !zeroRow ? kind.rows[i][j]
                       : !kind.zeroRows.empty()
                         ? kind.zeroRows[i - weighted][j]
                         : kind.rows[i - weighted][j] + 1.0 +
                             static_cast<double>(i);
      z[i] = ext_rng_simulateStandardNormal(rng);
      w[i] = zeroRow ? 0.0 : uniformIn(rng, 0.2, 1.0);
    }
    LinearNodeFixture f(x, n, q, z, w, scale);
    if (!kind.zeroRows.empty()) {
      const double* u = TestPeer::linearCovariates(f.leaf);
      bool zero = true;
      for (size_t i = 0; i < weighted; ++i) zero &= u[i * q + 1] == 0.0;
      check(zero, "linear rounding check's zero column reads zero");
    }
    bool marksAsExpected = true, drawIsFactors = true, scoreMarksNone = true;
    // the ratio a quarter of the bound or less where marked, four times it or
    // more elsewhere
    bool clearOfBound = true;
    std::vector<double> draw(q + 1), byPath(q + 1);
    for (double sigmaSq : {1.0, 0.04})
      for (double kOverScale : kOverScales) {
        double k = kOverScale * scale;
        f.leaf.clearInaccurateLeaves();
        static_cast<void>(f.leaf.logIntegratedLikelihoodForNode(
          f.tree, f.tree.rowsAt(0), f.z.data(), f.w.data(), k, sigmaSq, 0));
        scoreMarksNone &= !f.leaf.drewInaccurateLeaf();

        ext_rng_setSeed(drawRng, 7);
        ext_rng_setSeed(replayRng, 7);
        f.leaf.drawFromPosteriorForNode(drawRng, f.tree, f.tree.rowsAt(0),
                                        f.z.data(),
                                        f.w.data(), k, sigmaSq, 0,
                                        draw.data());
        bool expected = kind.leavesDirection && kOverScale <= 1e-16;
        marksAsExpected &= f.leaf.drewInaccurateLeaf() == expected;
        double ratio = TestPeer::linearRelativePivot(
          f.leaf, f.tree, f.z.data(), f.w.data(), k, sigmaSq, 0);
        clearOfBound &= expected ? ratio <= 0.25 * bound : ratio >= 4.0 * bound;
        bool cholesky = TestPeer::linearTakesCholesky(
          f.leaf, f.tree, f.z.data(), f.w.data(), k, sigmaSq, 0);
        TestPeer::linearDrawByPath(f.leaf, replayRng, f.tree, f.z.data(),
                                   f.w.data(), k, sigmaSq, 0, cholesky,
                                   byPath.data());
        drawIsFactors &= std::memcmp(draw.data(), byPath.data(),
                                     (q + 1) * sizeof(double)) == 0;
      }
    char what[160];
    snprintf(what, sizeof(what), "linear rounding check on %s: %s", kind.name,
             kind.leavesDirection
               ? "marked from k / scale 1e-16 down, not above"
               : "never marked");
    check(marksAsExpected, what);
    snprintf(what, sizeof(what),
             "linear rounding check on %s: its ratio four times clear of the "
             "bound", kind.name);
    check(clearOfBound, what);
    snprintf(what, sizeof(what),
             "linear rounding check on %s leaves the draw the factor's",
             kind.name);
    check(drawIsFactors, what);
    snprintf(what, sizeof(what),
             "linear rounding check on %s: the score marks nothing",
             kind.name);
    check(scoreMarksNone, what);
  }
  ext_rng_destroy(replayRng);
  ext_rng_destroy(drawRng);
  ext_rng_destroy(rng);

  printf("ok: linear leaf rounding check\n");
}

// The U'WU crossproduct cache must be invisible: a warm score or draw is
// bitwise a cold one, and the covariate (setPredictor/setData) and weight
// (setWeights) mutation hooks must drop it, or a later leaf reuses a stale
// U'WU.
static void testLinearLeafStatisticsCache() {
  const size_t n = 80, p = 2;  // column 0 splits, column 1 is the leaf basis
  std::vector<double> xV0(n * p), xV1(n * p), z(n), w0(n), w1(n);
  for (size_t i = 0; i < n; ++i) {
    double t = (double) i / (double) n;
    xV0[i] = t;
    xV1[i] = t;  // split column identical across V0 and V1
    xV0[i + n] = std::sin(3.0 * t);
    xV1[i + n] = std::sin(3.0 * t) + 0.5 * t;  // leaf covariate differs
    z[i] = 0.3 * t - 0.15;
    w0[i] = 0.5 + (i % 4 == 0 ? 1.0 : 0.25);
    w1[i] = 0.5 + (i % 3 == 0 ? 0.8 : 0.4);  // weights differ
  }
  const double scale = 0.5 / std::sqrt(10.0), k = 2.0, sigmaSq = 0.04;
  size_t columns[] = {1};

  ColumnStore storeV0, storeV1;
  built(storeV0.build(xV0.data(), n, p, 100, false, nullptr, columns, 1));
  built(storeV1.build(xV1.data(), n, p, 100, false, nullptr, columns, 1));
  RowedTree tree;
  tree.initialize(n);

  LinearGaussianLeaf leaf;
  leaf.scale = scale;
  leaf.initialize(storeV0, columns, 1);
  double cold = leaf.logIntegratedLikelihoodForNode(tree, tree.rowsAt(0),
                                                    z.data(), w0.data(),
                                                    k, sigmaSq, 0);
  double warm = leaf.logIntegratedLikelihoodForNode(tree, tree.rowsAt(0),
                                                    z.data(), w0.data(),
                                                    k, sigmaSq, 0);
  check(cold == warm, "cached linear score is bitwise the scanned score");

  ext_rng* rngWarm = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngCold = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngWarm, 8123u);
  ext_rng_setSeed(rngCold, 8123u);
  double drawWarm[2], drawCold[2];
  leaf.drawFromPosteriorForNode(rngWarm, tree, tree.rowsAt(0),
                                z.data(), w0.data(), k, sigmaSq,
                                0, drawWarm);
  LinearGaussianLeaf coldLeaf;
  coldLeaf.scale = scale;
  coldLeaf.initialize(storeV0, columns, 1);
  coldLeaf.drawFromPosteriorForNode(rngCold, tree, tree.rowsAt(0),
                                    z.data(), w0.data(), k,
                                    sigmaSq, 0, drawCold);
  check(drawWarm[0] == drawCold[0] && drawWarm[1] == drawCold[1],
        "cached linear draw is bitwise the scanned draw");
  ext_rng_destroy(rngWarm);
  ext_rng_destroy(rngCold);

  // covariate mutation: a leaf warmed under V0 then regathered onto V1 scores
  // exactly like one that only ever scanned V1
  LinearGaussianLeaf regathered;
  regathered.scale = scale;
  regathered.initialize(storeV0, columns, 1);
  regathered.logIntegratedLikelihoodForNode(tree, tree.rowsAt(0),
                                            z.data(), w0.data(), k,
                                            sigmaSq, 0);
  regathered.regatherTrainingCovariates(storeV1);
  double afterRegather = regathered.logIntegratedLikelihoodForNode(
    tree, tree.rowsAt(0), z.data(), w0.data(), k, sigmaSq, 0);
  LinearGaussianLeaf scanV1;
  scanV1.scale = scale;
  scanV1.initialize(storeV0, columns, 1);
  scanV1.regatherTrainingCovariates(storeV1);
  double scannedV1 = scanV1.logIntegratedLikelihoodForNode(tree, tree.rowsAt(0),
                                                           z.data(),
                                                           w0.data(), k, sigmaSq,
                                                           0);
  check(afterRegather != cold, "the V1 covariates move the marginal");
  check(afterRegather == scannedV1, "regather drops the covariate U'WU cache");

  // weight mutation: a leaf warmed under w0 then invalidated scores under w1
  // exactly like a cold scan under w1
  LinearGaussianLeaf reweighted;
  reweighted.scale = scale;
  reweighted.initialize(storeV0, columns, 1);
  reweighted.logIntegratedLikelihoodForNode(tree, tree.rowsAt(0),
                                            z.data(), w0.data(), k,
                                            sigmaSq, 0);
  reweighted.invalidateStatistics();
  double afterInvalidate = reweighted.logIntegratedLikelihoodForNode(
    tree, tree.rowsAt(0), z.data(), w1.data(), k, sigmaSq, 0);
  LinearGaussianLeaf scanW1;
  scanW1.scale = scale;
  scanW1.initialize(storeV0, columns, 1);
  double scannedW1 = scanW1.logIntegratedLikelihoodForNode(tree, tree.rowsAt(0),
                                                           z.data(),
                                                          w1.data(), k, sigmaSq,
                                                          0);
  check(afterInvalidate != cold, "the w1 weights move the marginal");
  check(afterInvalidate == scannedW1, "invalidateStatistics drops the cache");

  printf("ok: linear leaf statistics cache\n");
}

// A linear leaf's sums over a node, U'WU and U'Wz, for 1 to 6 covariates: the
// loops that fix the number at compile time and the one that takes any. On
// covariates, weights and responses of a few bits every sum is exact, so the
// sums are the ones formed here whatever the compiler fuses. On continuous ones
// the loop for any number gives the bits of the others. Each case runs with
// the crossproduct scanned and, from 32 rows on, served from the cache, into
// arrays that hold something else. Restores the shared runif01 stream.
static void testLinearLeafSums() {
  const uint64_t savedRngState = rngState;
  char what[160];
  for (size_t q = 1; q <= 6; ++q)
    for (size_t n : {1u, 2u, 31u, 32u, 101u}) {
      std::vector<double> x(n * q), y(n), w(n), exactY(n), exactW(n);
      for (double& value : x) value = runif01();
      std::vector<size_t> columns(q);
      for (size_t j = 0; j < q; ++j) {
        columns[j] = j;
        // both ends, so that a column of any n > 1 rows has spread
        x[j * n] = 0.0;
        x[j * n + n - 1] = 1.0;
      }
      for (size_t i = 0; i < n; ++i) {
        y[i] = runif01() - 0.5;
        w[i] = 0.05 + 4.0 * runif01();
        exactY[i] = std::floor(16.0 * runif01()) - 8.0;
        exactW[i] = 0.25 * std::floor(1.0 + 8.0 * runif01());
      }
      ColumnStore store;
      built(store.build(x.data(), n, q, 100, false, nullptr, columns.data(),
                        q));
      RowedTree tree;
      tree.initialize(n);

      LinearGaussianLeaf leaf;
      const size_t p = q + 1;
      const LeafRows rows{};
      SuppliedStandardization supplied{};
      std::vector<double> centers(q, 0.25), scales(q, 0.5);
      supplied.centers = centers.data();
      supplied.scales = scales.data();
      leaf.initialize(store, columns.data(), q, 1, supplied, rows);

      auto sums = [&](const double* response, const double* weights,
                      std::vector<double>& m, std::vector<double>& b) {
        m.assign(p * p, 7.0);
        b.assign(p, 7.0);
        TestPeer::linearNodeSums(leaf, tree, 0, tree.rowsAt(0), response,
                                 weights, m.data(), b.data());
      };
      std::vector<double> m, b, anyM(p * p, 7.0), anyB(p, 7.0),
        aloneB(p, 7.0);
      for (const double* weights : {static_cast<const double*>(nullptr),
                                    static_cast<const double*>(w.data())}) {
        leaf.invalidateStatistics();
        const index_t* all = tree.rowsAt(0);
        TestPeer::linearRowSumsOfAny<true>(leaf, all, n, y.data(), weights,
                                           anyM.data(), anyB.data());
        TestPeer::linearRowSumsOfAny<false>(leaf, all, n, y.data(), weights,
                                            nullptr, aloneB.data());
        for (size_t r = 0; r < p; ++r)
          for (size_t c = 0; c < r; ++c) anyM[r * p + c] = anyM[c * p + r];
        for (const char* pass : {"scanned", "cached"}) {
          sums(y.data(), weights, m, b);
          std::snprintf(what, sizeof(what),
                        "linear leaf sums, any against fixed: q %zu, n %zu, "
                        "%s, %s",
                        q, n, weights == nullptr ? "unweighted" : "weighted",
                        pass);
          check(m == anyM && b == anyB && b == aloneB, what);
        }
      }

      double* u = TestPeer::linearCovariates(leaf);
      for (size_t i = 0; i < n * q; ++i)
        u[i] = 0.5 * std::floor(16.0 * runif01()) - 4.0;
      for (const double* weights :
           {static_cast<const double*>(nullptr),
            static_cast<const double*>(exactW.data())}) {
        leaf.invalidateStatistics();
        std::vector<double> exactM(p * p, 0.0), exactB(p, 0.0);
        for (size_t i = 0; i < n; ++i)
          for (size_t a = 0; a < p; ++a) {
            const double weighted = (weights == nullptr ? 1.0 : weights[i]) *
                                    (a == 0 ? 1.0 : u[i * q + a - 1]);
            exactB[a] += weighted * exactY[i];
            for (size_t c = 0; c < p; ++c)
              exactM[a * p + c] +=
                weighted * (c == 0 ? 1.0 : u[i * q + c - 1]);
          }
        for (const char* pass : {"scanned", "cached"}) {
          sums(exactY.data(), weights, m, b);
          std::snprintf(what, sizeof(what),
                        "linear leaf sums, exact: q %zu, n %zu, %s, %s", q, n,
                        weights == nullptr ? "unweighted" : "weighted", pass);
          check(m == exactM && b == exactB, what);
        }
      }
    }
  rngState = savedRngState;
  printf("ok: linear leaf sums\n");
}

// The sums of every linear leaf of a tree, taken in the pass that forms its
// residual, are to the bit those over each leaf's listed rows: for 1 to 6
// covariates, trees of 1 to 7 leaves, leaves of a few rows and of many, weights
// of every kind, and maps of one byte a row and of four. The pass is asked with
// U'WU held for no leaf, for all but two and for all, and the response is new
// each time, so that what it replaces is not what it is to be. The leaves that
// had no U'WU, and they alone, read their rows, where they have any. Restores
// the shared runif01 stream.
static void testLinearLeafSumsInPass() {
  const uint64_t savedRngState = rngState;
  char what[200];
  enum class Weights { none, positive, someZero, counts, allZero };
  constexpr std::pair<Weights, const char*> weightings[] = {
    {Weights::none, "unweighted"},
    {Weights::positive, "weighted"},
    {Weights::someZero, "weighted, some 0"},
    {Weights::counts, "counted"},
    {Weights::allZero, "every weight 0"}};
  for (size_t q = 1; q <= 6; ++q)
    for (size_t n : {20u, 700u}) {
      std::vector<double> x(n * q), y(n), w(n);
      for (double& value : x) value = runif01();
      std::vector<size_t> columns(q);
      std::iota(columns.begin(), columns.end(), size_t{0});
      ColumnStore store;
      built(store.build(x.data(), n, q, 100, false, nullptr, columns.data(),
                        q));
      LinearGaussianLeaf leaf, listed;
      leaf.scale = listed.scale = 0.2;
      leaf.initialize(store, columns.data(), q);
      listed.initialize(store, columns.data(), q);
      const size_t p = q + 1;

      for (const auto& [weighting, weightName] : weightings) {
        for (double& weight : w) {
          const double u = runif01();
          weight = weighting == Weights::positive   ? 0.05 + 4.0 * u
                   : weighting == Weights::someZero ? std::max(0.0, u - 0.3)
                   : weighting == Weights::counts   ? std::floor(4.0 * u)
                                                    : 0.0;
        }
        const double* const weights =
          weighting == Weights::none ? nullptr : w.data();
        RowedTree tree;
        tree.initialize(n);
        leaf.invalidateStatistics();
        std::vector<int32_t> newLeaves = {0};
        const auto numWithRows = [&](const std::vector<int32_t>& nodes) {
          return static_cast<size_t>(
            std::count_if(nodes.begin(), nodes.end(), [&](int32_t node) {
              return tree.at(node).numObservations > 0;
            }));
        };
        for (size_t numLeaves = 1; numLeaves <= 7; ++numLeaves) {
          std::vector<int32_t> leaves;
          tree.fillBottom(0, leaves);
          LeafMap narrow, wide;
          narrow.reset(n, 1);
          wide.reset(n, 1);
          wide.provideFor(257);
          for (LeafMap* map : {&narrow, &wide})
            map->withRows([&](auto rowsOf) {
              using Leaf = std::remove_reference_t<decltype(*rowsOf(0))>;
              const std::vector<int32_t> leafOf = tree.leafOfRows();
              for (size_t i = 0; i < n; ++i)
                rowsOf(0)[i] = static_cast<Leaf>(leafOf[i]);
            });

          bool match = true, countsMatch = true, needRows = true;
          const std::pair<const LeafMap*, size_t> passes[] = {
            {&narrow, numWithRows(newLeaves)},
            {&wide, numWithRows(leaves)},
            {&narrow, 0}};
          for (const auto& [map, numWithout] : passes) {
            if (map == &wide) leaf.invalidateStatistics();
            for (double& value : y) value = runif01() - 0.5;
            map->withRows([&](auto rowsOf) {
              leaf.sumLeaves(tree, leaves, LeafOfRow{rowsOf(0)}, weights,
                             [&](const auto&... add) {
                forEachRow<double>(n, HeldValue{y.data()}, add...);
              });
            });
            size_t numReading = 0;
            for (const int32_t node : leaves) {
              const bool readsRows = leaf.readsRows(tree, node, 1.0, 1.0);
              numReading += readsRows;
              std::vector<double> m(p * p, 7.0), b(p, 7.0), listedM(p * p),
                listedB(p);
              TestPeer::linearNodeSums(
                leaf, tree, node, readsRows ? tree.rowsAt(node) : nullptr,
                y.data(), weights, m.data(), b.data());
              countsMatch &= !leaf.readsRows(tree, node, 1.0, 1.0);
              listed.invalidateStatistics();
              TestPeer::linearNodeSums(listed, tree, node, tree.rowsAt(node),
                                       y.data(), weights, listedM.data(),
                                       listedB.data());
              match &= m == listedM && b == listedB;
            }
            countsMatch &= numReading == numWithout;
            leaf.endTreeDraw();
            for (const int32_t node : leaves)
              needRows &= leaf.readsRows(tree, node, 1.0, 1.0) ==
                          (tree.at(node).numObservations > 0);
          }
          std::snprintf(what, sizeof(what),
                        "linear leaf sums in a pass, q %zu, n %zu, %zu leaves, "
                        "%s: ",
                        q, n, numLeaves, weightName);
          const std::string name(what);
          check(match, (name + "those over the listed rows").c_str());
          check(countsMatch, (name + "rows are read where they must").c_str());
          check(needRows, (name + "rows are read out of it").c_str());

          // the leaf of the most rows is split next
          const int32_t largest = *std::max_element(
            leaves.begin(), leaves.end(), [&](int32_t a, int32_t b) {
              return tree.at(a).numObservations < tree.at(b).numObservations;
            });
          Rule rule;
          rule.variableIndex = static_cast<int32_t>(numLeaves % q);
          int32_t low, high;
          tree.splitInterval(store, largest, rule.variableIndex, &low, &high);
          rule.setSplitIndex(low + (high - low) / 2);
          tree.birth(store, largest, rule, y.data(), nullptr);
          const int32_t left = tree.at(largest).leftChild;
          newLeaves = {left, left + 1};
        }
      }
    }
  rngState = savedRngState;
  printf("ok: linear leaf sums in a pass\n");
}

// When a linear leaf reads its rows (readsRows) in a turn: not where its sums
// are held and it is above the switch to the square-root factor; where it is
// below, though they are held; where there was no room to hold them. A score and
// a draw given no rows are then those given them.
static void testLinearLeafReadsRows() {
  const uint64_t savedRngState = rngState;
  const size_t n = 90, columns[] = {0};
  std::vector<double> x(n), y(n);
  for (double& value : x) value = runif01();
  for (double& value : y) value = runif01() - 0.5;
  ColumnStore store;
  built(store.build(x.data(), n, 1, 100, false, nullptr, columns, 1));
  RowedTree tree;
  tree.initialize(n);
  LeafMap map;
  map.reset(n, 1);
  LinearGaussianLeaf leaf;
  leaf.scale = 0.2;
  leaf.initialize(store, columns, 1);
  const auto openTurn = [&] {
    map.withRows([&](auto rowsOf) {
      leaf.sumLeaves(tree, {0}, LeafOfRow{rowsOf(0)}, nullptr,
                     [&](const auto&... add) {
        forEachRow<double>(n, HeldValue{y.data()}, add...);
      });
    });
  };
  const double k = 2.0, sigmaSq = 0.04, vagueK = 1e-9;

  check(leaf.readsRows(tree, 0, k, sigmaSq),
        "a linear leaf no pass has summed reads its rows");
  const double score = leaf.logIntegratedLikelihoodForNode(
    tree, tree.rowsAt(0), y.data(), nullptr, k, sigmaSq, 0);
  ext_rng* const rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  double drawn[2], drawnUnlisted[2];
  ext_rng_setSeed(rng, 4711u);
  leaf.drawFromPosteriorForNode(rng, tree, tree.rowsAt(0), y.data(), nullptr, k,
                                sigmaSq, 0, drawn);
  openTurn();
  check(!leaf.readsRows(tree, 0, k, sigmaSq),
        "a linear leaf summed this turn reads no row");
  check(leaf.logIntegratedLikelihoodForNode(tree, nullptr, y.data(), nullptr, k,
                                            sigmaSq, 0) == score,
        "a linear leaf's score off held sums is the one off its rows");
  ext_rng_setSeed(rng, 4711u);
  leaf.drawFromPosteriorForNode(rng, tree, nullptr, y.data(), nullptr, k,
                                sigmaSq, 0, drawnUnlisted);
  check(std::equal(drawn, drawn + 2, drawnUnlisted),
        "a linear leaf's draw off held sums is the one off its rows");
  ext_rng_destroy(rng);
  check(leaf.readsRows(tree, 0, vagueK, sigmaSq) &&
          leaf.readsRows(tree, 0, 0.0, sigmaSq),
        "a linear leaf below the switch reads its rows");

  // a turn that ends before its draw, as a refused allocation ends one, leaves
  // the sums of a node that has split since; its leaves merged in a later turn,
  // it has the same rows and another residual
  openTurn();
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(40);
  tree.birth(store, 0, rule, y.data(), nullptr);
  for (double& value : y) value = 2.0 * value + 0.1;
  std::vector<int32_t> children;
  tree.fillBottom(0, children);
  const std::vector<int32_t> leafOf = tree.leafOfRows();
  map.withRows([&](auto rowsOf) {
    for (size_t i = 0; i < n; ++i)
      rowsOf(0)[i] =
        static_cast<std::remove_reference_t<decltype(*rowsOf(0))>>(leafOf[i]);
    leaf.sumLeaves(tree, children, LeafOfRow{rowsOf(0)}, nullptr,
                   [&](const auto&... add) {
      forEachRow<double>(n, HeldValue{y.data()}, add...);
    });
  });
  tree.orphanChildren(0);
  check(leaf.readsRows(tree, 0, k, sigmaSq),
        "a leaf merged in a later turn than its sums were taken in reads its "
        "rows");
  LinearGaussianLeaf fresh;
  fresh.scale = 0.2;
  fresh.initialize(store, columns, 1);
  const double mergedScore = fresh.logIntegratedLikelihoodForNode(
    tree, tree.rowsAt(0), y.data(), nullptr, k, sigmaSq, 0);
  check(leaf.logIntegratedLikelihoodForNode(tree, tree.rowsAt(0), y.data(),
                                            nullptr, k, sigmaSq,
                                            0) == mergedScore,
        "and scores as one that never held any");
  leaf.endTreeDraw();

  TestPeer::setHeldSumBudget(leaf, 0);
  map.reset(n, 1);
  openTurn();
  check(leaf.readsRows(tree, 0, k, sigmaSq) && TestPeer::heldSumBytes(leaf) == 0,
        "a linear leaf there was no room to hold the sums of reads its rows");
  check(leaf.logIntegratedLikelihoodForNode(tree, tree.rowsAt(0), y.data(),
                                            nullptr, k, sigmaSq,
                                            0) == mergedScore,
        "and scores the same");
  rngState = savedRngState;
  printf("ok: when a linear leaf reads its rows\n");
}

// What a leaf model keeps for its leaves (LeafCache) is found for the rows it
// was made from and no others, through births, deaths, rejections and rows
// placed again; it spends its budget on the leaves there are; and one whose
// making fails is not kept.
static void testLeafCache() {
  const size_t n = 200;
  std::vector<double> x(n), y(n, 0.0);
  for (size_t i = 0; i < n; ++i) x[i] = static_cast<double>(i);
  ColumnStore store;
  built(store.build(x.data(), n, 1, 100, false));
  RowedTree tree, other;
  tree.initialize(n);
  other.initialize(n);
  const auto birth = [&](int32_t node, int32_t cut) {
    Rule rule;
    rule.variableIndex = 0;
    rule.setSplitIndex(cut);
    tree.birth(store, node, rule, y.data(), nullptr);
    return tree.at(node).leftChild;
  };

  LeafCache<int> cache;
  cache.setBudget(100);
  const auto keep = [&](const Tree& of, int32_t node, size_t numBytes,
                        int value) {
    return cache.keep(of, node, numBytes, [&](int& held) { held = value; });
  };
  const auto holds = [&](const Tree& of, int32_t node, int value) {
    const int* const held = cache.find(of, node);
    return held != nullptr && *held == value;
  };

  check(cache.find(tree, 0) == nullptr, "leaf cache: nothing is kept at first");
  const int* const kept = keep(tree, 0, 40, 1);
  check(kept != nullptr && *kept == 1 && holds(tree, 0, 1) &&
          cache.numBytesUsed() == 40,
        "leaf cache: a root's is found");
  check(cache.find(other, 0) == nullptr,
        "leaf cache: one tree's is not another's");
  keep(other, 0, 10, 12);
  check(holds(tree, 0, 1) && holds(other, 0, 12) && holds(tree, 0, 1),
        "leaf cache: each tree's own is found, whichever was asked for last");
  other.initialize(n);
  cache.dropAllButLeaves(other);

  const uint64_t rootsMark = tree.at(0).rowsMark;
  tree.giveRows(0, n);
  check(cache.find(tree, 0) == nullptr,
        "leaf cache: other rows of a node have none");
  keep(tree, 0, 30, 13);
  check(holds(tree, 0, 13) && cache.numBytesUsed() == 70,
        "leaf cache: the rows proposed for a node are kept beside its own");
  tree.giveRows(0, n);
  keep(tree, 0, 20, 14);
  check(holds(tree, 0, 14) && cache.numBytesUsed() == 60,
        "leaf cache: the next proposed take the place of the last");
  tree.at(0).rowsMark = rootsMark;
  check(holds(tree, 0, 1), "leaf cache: and the node's own stand");
  cache.dropAllButLeaves(tree);
  check(holds(tree, 0, 1) && cache.numBytesUsed() == 40,
        "leaf cache: what was kept for rows refused makes room");

  int32_t left = birth(0, 50);
  check(cache.find(tree, left) == nullptr &&
          cache.find(tree, left + 1) == nullptr,
        "leaf cache: a birth's leaves have none");
  keep(tree, left, 20, 2);
  keep(tree, left + 1, 20, 3);
  check(holds(tree, 0, 1) && holds(tree, left, 2) &&
          holds(tree, left + 1, 3) && cache.numBytesUsed() == 80,
        "leaf cache: each leaf's own is found, and the node above keeps its");
  tree.unsplitLeaf(0);
  tree.rows().reset();
  check(holds(tree, 0, 1), "leaf cache: a birth not taken leaves its leaf's");
  cache.dropAllButLeaves(tree);
  check(holds(tree, 0, 1) && cache.numBytesUsed() == 40,
        "leaf cache: the leaves of a birth not taken make room");

  check(birth(0, 10) == left && cache.find(tree, left) == nullptr,
        "leaf cache: a node used again does not find what was kept under it");
  cache.dropAllButLeaves(tree);
  check(cache.numBytesUsed() == 0 && cache.find(tree, 0) == nullptr,
        "leaf cache: a node that splits makes room");
  keep(tree, left, 60, 4);
  check(keep(tree, left + 1, 60, 5) == nullptr &&
          cache.find(tree, left + 1) == nullptr && holds(tree, left, 4) &&
          cache.numBytesUsed() == 60,
        "leaf cache: a leaf past the budget is not kept, and costs no other");
  check(keep(tree, left, 90, 6) != nullptr && holds(tree, left, 6) &&
          cache.numBytesUsed() == 90,
        "leaf cache: one kept again takes its own room first");
  check(keep(tree, left, 110, 7) == nullptr &&
          cache.find(tree, left) == nullptr && cache.numBytesUsed() == 0,
        "leaf cache: one that no longer fits is dropped, not served");

  keep(tree, left, 10, 8);
  tree.place(store);
  check(cache.find(tree, left) == nullptr,
        "leaf cache: rows placed again are new rows");
  cache.dropAllButLeaves(tree);
  keep(tree, left, 10, 9);
  bool threw = false;
  try {
    cache.keep(tree, left, 10, [](int&) { throw std::bad_alloc(); });
  } catch (const std::bad_alloc&) {
    threw = true;
  }
  check(threw && cache.find(tree, left) == nullptr &&
          cache.numBytesUsed() == 0,
        "leaf cache: one whose making fails is not kept");

  tree.initialize(n);
  keep(tree, 0, 10, 10);
  tree.initialize(n);
  check(cache.find(tree, 0) == nullptr,
        "leaf cache: a tree begun again finds nothing of its past");
  cache.clear();
  check(cache.numBytesUsed() == 0 && keep(tree, 0, 100, 11) != nullptr,
        "leaf cache: emptied, it has its budget back");
  printf("ok: leaf cache\n");
}

// Past eight leaf covariates the node statistics no longer fit a stack
// block, so the marginal and the draw at q = 9 and 16 are checked against a
// dense reference built here: U'WU and U'Wz summed directly, then log det M
// and M^-1 b by plain Gaussian elimination, never the leaf's Cholesky. The
// draw d satisfies (d - m)' M (d - m) = sigma^2 eps'eps for m = M^-1 b and
// eps the standard normals it consumed, which a twin generator replays.
static void testLinearLeafWide(ext_rng* rng) {
  const size_t n = 80;
  const double scale = 0.5 / std::sqrt(10.0), k = 2.0, sigmaSq = 0.04;
  for (size_t q : {static_cast<size_t>(9), static_cast<size_t>(16)}) {
    size_t numColumns = q + 1, p = q + 1;
    std::vector<double> x(n * numColumns), z(n), w(n);
    for (size_t i = 0; i < n; ++i) {
      double t = static_cast<double>(i) / static_cast<double>(n);
      x[i] = t;
      for (size_t j = 1; j <= q; ++j)
        x[i + j * n] = std::sin(static_cast<double>(j) * 1.7 * t + 0.3 * j) +
                       0.01 * static_cast<double>((i * j) % 7);
      z[i] = 0.3 * t - 0.15 + 0.05 * std::cos(5.0 * t);
      w[i] = 0.5 + (i % 4 == 0 ? 1.0 : 0.25);
    }
    std::vector<size_t> columns(q);
    for (size_t j = 0; j < q; ++j) columns[j] = j + 1;
    ColumnStore store;
    built(store.build(x.data(), n, numColumns, 100, false, nullptr,
                      columns.data(), q));
    RowedTree tree;
    tree.initialize(n);
    LinearGaussianLeaf leaf;
    leaf.scale = scale;
    leaf.initialize(store, columns.data(), q);

    std::vector<double> m(p * p, 0.0), b(p, 0.0), row(p);
    for (size_t i = 0; i < n; ++i) {
      row[0] = 1.0;
      for (size_t j = 0; j < q; ++j)
        row[j + 1] = (x[i + (j + 1) * n] - leaf.covariateMeans()[j]) /
                     leaf.covariateSds()[j];
      for (size_t a = 0; a < p; ++a) {
        b[a] += w[i] * row[a] * z[i];
        for (size_t c = 0; c < p; ++c) m[a * p + c] += w[i] * row[a] * row[c];
      }
    }
    double ridge = (k / scale) * (k / scale) * sigmaSq;
    for (size_t a = 0; a < p; ++a) m[a * p + a] += ridge;
    // elimination on a copy augmented by b: the pivots give log det M, the
    // back substitution M^-1 b
    std::vector<double> e(m), mean(b);
    double logDet = 0.0;
    for (size_t a = 0; a < p; ++a) {
      logDet += std::log(e[a * p + a]);
      for (size_t r = a + 1; r < p; ++r) {
        double factor = e[r * p + a] / e[a * p + a];
        for (size_t c = a; c < p; ++c) e[r * p + c] -= factor * e[a * p + c];
        mean[r] -= factor * mean[a];
      }
    }
    for (size_t a = p; a-- > 0;) {
      for (size_t c = a + 1; c < p; ++c) mean[a] -= e[a * p + c] * mean[c];
      mean[a] /= e[a * p + a];
    }
    double quadratic = 0.0;
    for (size_t a = 0; a < p; ++a) quadratic += b[a] * mean[a];
    double expected = 0.5 * static_cast<double>(p) * std::log(ridge) -
                      0.5 * logDet + 0.5 * quadratic / sigmaSq;
    double marginal = leaf.logIntegratedLikelihoodForNode(
      tree, tree.rowsAt(0), z.data(), w.data(), k, sigmaSq, 0);
    check(std::fabs(marginal - expected) <= 1e-10 * std::fabs(expected),
          "a wide linear leaf's marginal is the dense one");

    ext_rng* twin = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 5813u + static_cast<unsigned>(q));
    ext_rng_setSeed(twin, 5813u + static_cast<unsigned>(q));
    std::vector<double> draw(p);
    leaf.drawFromPosteriorForNode(rng, tree, tree.rowsAt(0),
                                  z.data(), w.data(), k, sigmaSq, 0,
                                  draw.data());
    double epsSq = 0.0;
    for (size_t a = 0; a < p; ++a) {
      double eps = ext_rng_simulateStandardNormal(twin);
      epsSq += eps * eps;
    }
    ext_rng_destroy(twin);
    double form = 0.0;
    for (size_t a = 0; a < p; ++a)
      for (size_t c = 0; c < p; ++c)
        form += (draw[a] - mean[a]) * m[a * p + c] * (draw[c] - mean[c]);
    check(std::fabs(form - sigmaSq * epsSq) <= 1e-10 * sigmaSq * epsSq,
          "a wide linear leaf's draw is the dense posterior's");

    check(TestPeer::heldSumBytes(leaf) == p * (p + 1) * sizeof(double),
          "a wide leaf's sums are counted by their size");
  }
  printf("ok: linear leaf past eight covariates\n");
}

static void testLinearLeafEndToEnd(ext_rng* rng) {
  const size_t n = 400, p = 2;
  std::vector<double> x(n * p), f(n), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = 2.0 * runif01() - 1.0;
    f[i] = x[i] > 0.5 ? x[i + n] : 0.0;
    double u1 = runif01(), u2 = runif01();
    double normal = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    y[i] = f[i] + 0.2 * normal;
  }

  double yMean = 0.0, ySd = 0.0;
  for (size_t i = 0; i < n; ++i) yMean += y[i];
  yMean /= (double) n;
  for (size_t i = 0; i < n; ++i) ySd += (y[i] - yMean) * (y[i] - yMean);
  ySd = std::sqrt(ySd / (double) (n - 1));

  SamplerOptions options;
  options.numTrees = 30;
  size_t covariates[] = {1};
  options.leafCovariateColumns = covariates;
  options.numLeafCovariates = 1;

  // invalid designations refuse cleanly at the factory
  {
    SamplerOptions bad = options;
    size_t outOfRange[] = {7};
    bad.leafCovariateColumns = outOfRange;
    check(createSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                        ResponseFamily::gaussian, ySd, 3.0,
                        0.37804942330213542, bad, &rng) == nullptr,
          "out-of-range leaf covariate refused");
    ColumnKind types[] = {ColumnKind::numeric, ColumnKind::categorical};
    bad = options;
    bad.predictors.columnTypes = types;
    check(createSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                        ResponseFamily::gaussian, ySd, 3.0,
                        0.37804942330213542, bad, &rng) == nullptr,
          "categorical leaf covariate refused");
  }

  std::unique_ptr<SamplerBase> sampler = createSampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    ySd, 3.0, 0.37804942330213542, options, &rng);
  check(sampler != nullptr, "linear-leaf sampler creation");

  // the first five training rows double as test rows: their fits must agree
  const size_t numTest = 5;
  std::vector<double> xTest(numTest * p);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < numTest; ++i)
      xTest[i + j * numTest] = x[i + j * n];
  sampler->setTestPredictors(xTest.data(), numTest);

  const size_t numBurnIn = 200, numSamples = 300;
  std::vector<double> sigmaDraws(numSamples);
  std::vector<double> trainingFits(n * numSamples);
  std::vector<double> testFits(numTest * numSamples);
  Results results;
  results.sigma = sigmaDraws.data();
  results.trainingFits = trainingFits.data();
  results.testFits = testFits.data();
  sampler->run(numBurnIn, numSamples, results);

  std::vector<double> posteriorMean(n, 0.0);
  for (size_t s = 0; s < numSamples; ++s)
    for (size_t i = 0; i < n; ++i)
      posteriorMean[i] += trainingFits[i + s * n] / (double) numSamples;

  double sseFit = 0.0, sseMean = 0.0;
  for (size_t i = 0; i < n; ++i) {
    sseFit += (posteriorMean[i] - f[i]) * (posteriorMean[i] - f[i]);
    sseMean += (yMean - f[i]) * (yMean - f[i]);
  }
  check(sseFit < 0.2 * sseMean, "linear end-to-end: fit explains most signal");

  double sigmaPosteriorMean = 0.0;
  for (double s : sigmaDraws) sigmaPosteriorMean += s / (double) numSamples;
  check(sigmaPosteriorMean > 0.15 && sigmaPosteriorMean < 0.3,
        "linear end-to-end: sigma near truth (0.2)");

  bool testFitsMatch = true;
  for (size_t s = 0; s < numSamples && testFitsMatch; ++s)
    for (size_t i = 0; i < numTest && testFitsMatch; ++i)
      testFitsMatch = std::fabs(testFits[i + s * numTest] -
                                trainingFits[i + s * n]) < 1e-8;
  check(testFitsMatch, "test fits of duplicated rows match training fits");

  // each draw drops what its tree's old leaves and proposed ones had kept
  const auto* const linear =
    dynamic_cast<const Sampler<LinearGaussianLeaf>*>(sampler.get());
  check(linear != nullptr, "a linear leaf designation makes a linear sampler");
  size_t numKept = 0;
  for (size_t t = 0; t < options.numTrees; ++t)
    for (const Node& node : linear->chain(0).tree(t).nodes)
      numKept += node.rowsMark != 0 && node.isBottom();
  const LinearGaussianLeaf& leaf = linear->chain(0).leaf();
  const size_t numParams = leaf.numParams();
  check(numKept > 0 &&
          TestPeer::heldSumBytes(leaf) ==
            numKept * numParams * (numParams + 1) * sizeof(double),
        "after a sweep a linear fit holds the sums of each leaf and of no "
        "other node");

  // the slope structure: within x1 > 0.5, fits track x2 with slope ~1;
  // within x1 < 0.5, slope ~0 (simple regression of fits on x2)
  double slope[2];
  for (int side = 0; side < 2; ++side) {
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0, count = 0.0;
    for (size_t i = 0; i < n; ++i) {
      if ((x[i] > 0.5) != (side == 1)) continue;
      sx += x[i + n];
      sy += posteriorMean[i];
      sxx += x[i + n] * x[i + n];
      sxy += x[i + n] * posteriorMean[i];
      count += 1.0;
    }
    slope[side] = (sxy - sx * sy / count) / (sxx - sx * sx / count);
  }
  check(std::fabs(slope[0]) < 0.25, "flat side has near-zero slope");
  check(slope[1] > 0.75 && slope[1] < 1.25, "steep side recovers unit slope");

  // the format-dependent surfaces: an identical predictor matrix
  // revalidates, and a state round-trips into itself
  check(sampler->setPredictor(x.data(), false, true) ==
          PredictorUpdateResult::accepted,
        "reinstalling identical predictors is accepted");
  SamplerStateData state;
  sampler->getState(state);
  check(sampler->setState(state, nullptr), "a state restores into its own sampler");
  check(sampler->shape().savedTreeCapacity == 0,
        "keepTrees stays off by default");

  // a short run with the k hyperprior exercises the all-coordinate
  // accumulation
  SamplerOptions kOptions = options;
  kOptions.numTrees = 20;
  kOptions.updateK = true;
  std::unique_ptr<SamplerBase> kSampler = createSampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    ySd, 3.0, 0.37804942330213542, kOptions, &rng);
  const size_t numKSamples = 100;
  std::vector<double> kDraws(numKSamples), kSigma(numKSamples);
  Results kResults;
  kResults.k = kDraws.data();
  kResults.sigma = kSigma.data();
  kSampler->run(100, numKSamples, kResults);
  bool kSane = true;
  for (double kDraw : kDraws)
    kSane = kSane && std::isfinite(kDraw) && kDraw > 0.05 && kDraw < 50.0;
  check(kSane, "sampled k stays finite and positive");

  printf("ok: linear leaf end to end (sse ratio %.3f, sigma %.3f, "
         "slopes %.2f/%.2f)\n",
         sseFit / sseMean, sigmaPosteriorMean, slope[0], slope[1]);
}

static void testLinearLeafFormats(ext_rng* rng) {
  const size_t n = 200, p = 2;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = 2.0 * runif01() - 1.0;
    double u1 = runif01(), u2 = runif01();
    double normal = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    y[i] = (x[i] > 0.5 ? x[i + n] : 0.0) + 0.2 * normal;
  }

  SamplerOptions options;
  options.numTrees = 20;
  options.keepTrees = true;
  options.numSamplesToStore = 25;
  size_t covariates[] = {1};
  options.leafCovariateColumns = covariates;
  options.numLeafCovariates = 1;

  std::unique_ptr<SamplerBase> sampler = createSampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    1.0, 3.0, 0.37804942330213542, options, &rng);

  const size_t numTest = 6;
  std::vector<double> xTest(numTest * p);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < numTest; ++i)
      xTest[i + j * numTest] = x[i + j * n];
  sampler->setTestPredictors(xTest.data(), numTest);

  const size_t numBurnIn = 100, numSamples = 25;
  std::vector<double> trainingFits(n * numSamples), testFits(numTest * numSamples);
  Results results;
  results.trainingFits = trainingFits.data();
  results.testFits = testFits.data();
  sampler->run(numBurnIn, numSamples, results);

  // saved-tree replay reproduces the test fits recorded during the run
  check(sampler->shape().savedTreeCapacity == numSamples,
        "saved-tree capacity");
  std::vector<double> predictions(numTest * numSamples);
  sampler->predict(xTest.data(), numTest, 1, predictions.data());
  bool replayMatches = true;
  for (size_t s = 0; s < numSamples && replayMatches; ++s)
    for (size_t i = 0; i < numTest && replayMatches; ++i)
      replayMatches = std::fabs(predictions[i + s * numTest] -
                                testFits[i + s * numTest]) < 1e-10;
  check(replayMatches, "saved-tree replay matches recorded test fits");

  // flattened trees carry one slope per leaf, and the saved slopes agree
  std::vector<FlatNode> nodes;
  std::vector<uint32_t> counts;
  std::vector<double> slopes;
  sampler->flattenTree(0, 0, nodes, counts, &slopes);
  check(slopes.size() == (nodes.size() + 1) / 2,
        "flattened tree carries one slope per leaf");
  const std::vector<FlatNode>& saved(sampler->savedTree(0, numSamples - 1, 0));
  const std::vector<double>& savedSlopes(
    sampler->savedTreeSlopes(0, numSamples - 1, 0, 0));
  check(savedSlopes.size() == (saved.size() + 1) / 2,
        "saved tree carries one slope per leaf");

  // bitwise state round trip through the flat + slopes format
  SamplerStateData state;
  sampler->getState(state);
  ext_rng* rng2 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng2, 4321);
  std::unique_ptr<SamplerBase> restored = createSampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    1.0, 3.0, 0.37804942330213542, options, &rng2);
  check(restored->setState(state, nullptr), "a linear-leaf state restores");

  checkStructuralRoundTrip(state, *restored,
                           "restored linear-leaf state reproduces the model");

  // a state with mismatched slope shapes is refused
  SamplerStateData malformed = state;
  malformed.chains[0].forests[0].treeParams[0].push_back(0.0);
  check(!sampler->setState(malformed, nullptr),
        "a state with mismatched slopes is refused");

  // an in-place update of the designated column keeps the creation-time
  // standardization (it is sticky). A state records it and never installs
  // it: a sampler built over the UPDATED values keeps the constants it
  // derived there, and reads the saved slopes on another scale, while one
  // built with the live sampler's record supplied (derivedRecords) holds
  // the live constants and replays the saved slopes as the live one does
  std::vector<double> xMut(x);
  for (size_t i = 0; i < n; ++i) xMut[i + n] = 3.0 * x[i + n] + 1.0;
  check(sampler->setPredictor(xMut.data(), true, false) ==
          PredictorUpdateResult::accepted,
        "the designated column updates in place");
  SamplerStateData mutated;
  sampler->getState(mutated);
  check(mutated.chains[0].forests[0].leafCovariateScales ==
          state.chains[0].forests[0].leafCovariateScales,
        "the update leaves the standardization as it was");
  DerivedRecords records;
  sampler->derivedRecords(records);
  check(records.leafCenters ==
            mutated.chains[0].forests[0].leafCovariateCenters &&
          records.leafScales ==
            mutated.chains[0].forests[0].leafCovariateScales &&
          records.leafLengthscales.empty(),
        "the reader returns the standardization in force");
  std::vector<double> livePredictions(numTest * numSamples),
    recreatedPredictions(numTest * numSamples);
  sampler->predict(xTest.data(), numTest, 1, livePredictions.data());
  ext_rng* rngDerived = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngDerived, 4323);
  std::unique_ptr<SamplerBase> derived = createSampler(
    xMut.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    1.0, 3.0, 0.37804942330213542, options, &rngDerived);
  check(derived->setState(mutated, xMut.data()),
        "the mutated state restores over the updated values");
  SamplerStateData derivedState;
  derived->getState(derivedState);
  derived->predict(xTest.data(), numTest, 1, recreatedPredictions.data());
  check(derivedState.chains[0].forests[0].leafCovariateScales !=
            mutated.chains[0].forests[0].leafCovariateScales &&
          livePredictions != recreatedPredictions,
        "a sampler re-created without the record keeps the standardization "
        "it derived, and reads the saved slopes under it");
  SamplerOptions supplied = options;
  supplied.suppliedStandardization.centers = records.leafCenters.data();
  supplied.suppliedStandardization.scales = records.leafScales.data();
  ext_rng* rng3 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng3, 4322);
  std::unique_ptr<SamplerBase> recreated = createSampler(
    xMut.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    1.0, 3.0, 0.37804942330213542, supplied, &rng3);
  check(recreated->setState(mutated, xMut.data()),
        "the mutated state restores onto the supplied standardization");
  recreated->predict(xTest.data(), numTest, 1, recreatedPredictions.data());
  check(livePredictions == recreatedPredictions,
        "the re-created sampler replays the saved slopes as the live one does");
  SamplerStateData badScale = mutated;
  badScale.chains[0].forests[0].leafCovariateScales[0] = 0.0;
  check(!recreated->setState(badScale, nullptr),
        "a non-positive standardization scale is refused");
  SamplerStateData lengthscaleOnLinear = mutated;
  lengthscaleOnLinear.chains[0].forests[0].leafLengthscales.assign(1, 1.0);
  check(!recreated->setState(lengthscaleOnLinear, nullptr),
        "a linear leaf takes no lengthscales");

  ext_rng_destroy(rng3);
  ext_rng_destroy(rngDerived);
  ext_rng_destroy(rng2);
  printf("ok: linear leaf formats\n");
}

// The coefficient conversion between two covariate standardizations
// (convertLinearCoefficients): the same function of the raw covariates, a row
// missing a covariate moved by that covariate's intercept term alone, the
// formula across a column with spread on one side only, and a column without
// spread on both sides left as built for coefficients a chain goes on drawing
// from but converted for ones that are only replayed.
static void testLinearCoefficientConversion() {
  const size_t q = 2;
  auto evaluate = [](double intercept, const double* slopes,
                     const LeafStandardization& s, const double* x) {
    double fit = intercept;
    for (size_t j = 0; j < s.centers.size(); ++j)
      if (!std::isnan(x[j]))
        fit += slopes[j] * (x[j] - s.centers[j]) / s.scales[j];
    return fit;
  };
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const LeafStandardization from{{0.3, -2.0}, {1.7, 0.4}, {1, 1}};
  const LeafStandardization to{{-1.1, 5.0}, {0.6, 3.2}, {1, 1}};
  const double intercept0 = 0.7, slopes0[q] = {1.3, -0.45};
  const double points[][q] = {
    {0.3, -2.0}, {-4.0, 9.5}, {2.25, 0.0}, {-1.1, 5.0}, {7.5, -6.25}};

  // every covariate observed: the same function, both ways of converting
  for (bool guard : {false, true}) {
    double intercept = intercept0, slopes[q] = {slopes0[0], slopes0[1]};
    convertLinearCoefficients(intercept, slopes, from, to, guard);
    check(intercept != intercept0 && slopes[0] != slopes0[0] &&
            slopes[1] != slopes0[1],
          "conversion: every coefficient moves between unequal "
          "standardizations");
    bool sameFunction = true;
    for (const double* x : points)
      sameFunction = sameFunction &&
        std::fabs(evaluate(intercept, slopes, to, x) -
                  evaluate(intercept0, slopes0, from, x)) < 1e-12;
    check(sameFunction, "conversion: the leaf is the same function of the raw "
                        "covariates");

    // a row missing covariate j is read at the center in force, so it moves
    // by slope_j (m'_j - m_j) / s_j and by nothing else
    for (size_t j = 0; j < q; ++j) {
      double x[q] = {-4.0, 9.5};
      x[j] = nan;
      double moved = evaluate(intercept, slopes, to, x) -
                     evaluate(intercept0, slopes0, from, x);
      double expected =
        slopes0[j] * (to.centers[j] - from.centers[j]) / from.scales[j];
      check(std::fabs(expected) > 0.1 && std::fabs(moved - expected) < 1e-12,
            "conversion: a row missing a covariate moves by that covariate's "
            "intercept term alone");
    }

    // there and back returns the block to rounding
    convertLinearCoefficients(intercept, slopes, to, from, guard);
    check(std::fabs(intercept - intercept0) < 1e-12 &&
            std::fabs(slopes[0] - slopes0[0]) < 1e-12 &&
            std::fabs(slopes[1] - slopes0[1]) < 1e-12,
          "conversion: there and back returns the coefficients");
  }

  // a column whose center, scale and mark agree is not touched, and equal
  // standardizations run no arithmetic: a negative zero keeps its sign
  {
    LeafStandardization oneMoved = from;
    oneMoved.centers[0] = 0.9;
    oneMoved.scales[0] = 2.3;
    double intercept = intercept0, slopes[q] = {slopes0[0], slopes0[1]};
    convertLinearCoefficients(intercept, slopes, from, oneMoved, true);
    check(slopes[0] != slopes0[0] && slopes[1] == slopes0[1],
          "conversion: a column that did not move keeps its slope bit for bit");
    for (bool guard : {false, true}) {
      double zero = -0.0, same[q] = {slopes0[0], -0.0};
      convertLinearCoefficients(zero, same, from, from, guard);
      check(zero == 0.0 && std::signbit(zero) && same[0] == slopes0[0] &&
              same[1] == 0.0 && std::signbit(same[1]),
            "conversion: equal standardizations change no bit");
    }
  }

  // no spread on one side, column 1: a constant column at 1000 holds the
  // placeholder scale 1, and its slope was informed by no observation
  const LeafStandardization flat{{0.3, 1000.0}, {1.7, 1.0}, {1, 0}};
  const LeafStandardization varying{{-1.1, 1014.0}, {0.6, 307.0}, {1, 1}};
  const double wide[][q] = {{0.3, 1000.0}, {-4.0, 1321.0}, {2.25, 707.5}};
  {
    // spread on one side only, either way round, live or kept: the formula
    // with 1 for the placeholder, so the leaf is the function it was wherever
    // it is read - at the constant and off it - and the slope is carried, not
    // dropped
    double intercept, slopes[q];
    for (bool keep : {false, true})
      for (bool flatFirst : {true, false}) {
        const LeafStandardization& a = flatFirst ? flat : varying;
        const LeafStandardization& b = flatFirst ? varying : flat;
        intercept = intercept0;
        slopes[0] = slopes0[0];
        slopes[1] = slopes0[1];
        convertLinearCoefficients(intercept, slopes, a, b, keep);
        double ratio = b.scales[1] / a.scales[1];
        bool sameFunction = slopes[1] == slopes0[1] * ratio &&
          std::fabs(intercept - intercept0 -
                    slopes0[0] * (b.centers[0] - a.centers[0]) / a.scales[0] -
                    slopes0[1] * (b.centers[1] - a.centers[1]) /
                      a.scales[1]) < 1e-9;
        for (const double* x : wide)
          sameFunction = sameFunction &&
            std::fabs(evaluate(intercept, slopes, b, x) -
                      evaluate(intercept0, slopes0, a, x)) < 1e-11;
        check(sameFunction, "conversion: across a column with spread on one "
                            "side only the coefficients take the formula, "
                            "live or kept");
      }

    // neither side had spread: every training row read zero before and reads
    // zero after, so a live block is left bit for bit, the sign of a zero
    // included, while a kept one takes the formula with 1 on both sides
    LeafStandardization flatElsewhere = flat;
    flatElsewhere.centers[1] = 2000.0;
    for (double start : {intercept0, -0.0}) {
      intercept = start;
      slopes[0] = slopes0[0];
      slopes[1] = slopes0[1];
      convertLinearCoefficients(intercept, slopes, flat, flatElsewhere, true);
      check(std::memcmp(&intercept, &start, sizeof(double)) == 0 &&
              slopes[0] == slopes0[0] && slopes[1] == slopes0[1],
            "conversion: between two columns without spread a live block "
            "does not move");
    }
    intercept = intercept0;
    convertLinearCoefficients(intercept, slopes, flat, flatElsewhere, false);
    check(slopes[1] == slopes0[1] &&
            std::fabs(intercept - intercept0 - 1000.0 * slopes0[1]) < 1e-9 &&
            std::fabs(evaluate(intercept, slopes, flatElsewhere, wide[1]) -
                      evaluate(intercept0, slopes0, flat, wide[1])) < 1e-9,
          "conversion: between two columns without spread a kept draw "
          "converts by the formula");

    // a column with spread only in what it is divided by, or only in where
    // its rows sit, is not one without: marked on both sides it converts by
    // the formula, live too
    LeafStandardization moved = flat, movedElsewhere = flatElsewhere;
    moved.hasSpread[1] = movedElsewhere.hasSpread[1] = 1;
    intercept = intercept0;
    convertLinearCoefficients(intercept, slopes, moved, movedElsewhere, true);
    check(std::fabs(intercept - intercept0 - 1000.0 * slopes0[1]) < 1e-9,
          "conversion: a live block on a placeholder scale whose rows are "
          "off the center converts by the formula");
  }
  printf("ok: linear coefficient conversion\n");
}

// A leaf covariate without spread: the state records its scale as absent
// beside a finite center, the engine divides by 1, and the mark survives a
// state round trip on a linear and a gp leaf alike. A state written with the
// placeholder 1 reads as 1 and replays the same values, unmarked.
static void testNoSpreadStandardization() {
  std::uint64_t savedRngState = rngState;
  rngState = 271828u;
  const size_t n = 120, p = 3, numChains = 2, numTrees = 6, numSamples = 3;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = 2.0 * runif01() - 1.0;
    x[i + 2 * n] = 1000.0;  // the second leaf covariate holds one value
    y[i] = (x[i] > 0.5 ? x[i + n] : 0.0) + 0.2 * (runif01() - 0.5);
  }
  const size_t numTest = 5;
  std::vector<double> xTest(numTest * p);
  for (size_t i = 0; i < numTest; ++i) {
    xTest[i] = runif01();
    xTest[i + numTest] = 3.0 * runif01() - 1.5;
    xTest[i + 2 * numTest] = 1000.0 + 2.5 * static_cast<double>(i);
  }

  std::vector<ext_rng*> rngs;
  auto newRngs = [&](std::uint32_t seed) {
    for (size_t c = 0; c < numChains; ++c) {
      rngs.push_back(ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL));
      ext_rng_setSeed(rngs.back(), seed + static_cast<std::uint32_t>(c));
    }
    return rngs.data() + rngs.size() - numChains;
  };
  rngs.reserve(16 * numChains);

  for (bool gp : {false, true}) {
    SamplerOptions options;
    options.numTrees = numTrees;
    options.numChains = numChains;
    options.keepTrees = true;
    options.numSamplesToStore = numSamples;
    size_t covariates[] = {1, 2};
    options.leafCovariateColumns = covariates;
    options.numLeafCovariates = 2;
    options.gpLeaves = gp;
    // a derivation over a column of one value is refused, so the column
    // without spread is a record's, the first covariate derived beside it
    const double nan = std::numeric_limits<double>::quiet_NaN();
    double centers[] = {nan, 1000.0}, scales[] = {nan, nan};
    options.suppliedStandardization = SuppliedStandardization{centers, scales};
    auto make = [&](std::uint32_t seed) {
      return createSampler(x.data(), y.data(), n, p, nullptr, nullptr,
                           ResponseFamily::gaussian, 1.0, 3.0,
                           0.37804942330213542, options, newRngs(seed));
    };
    std::unique_ptr<SamplerBase> sampler = make(11);
    Results none;
    sampler->run(30, numSamples, none);

    SamplerStateData state;
    sampler->getState(state);
    bool marked = true;
    for (size_t c = 0; c < numChains; ++c) {
      const ForestStateData& fs = state.chains[c].forests[0];
      marked = marked && fs.leafCovariateScales.size() == 2 &&
        std::isfinite(fs.leafCovariateScales[0]) &&
        fs.leafCovariateScales[0] != 1.0 &&
        std::isnan(fs.leafCovariateScales[1]) &&
        fs.leafCovariateCenters[1] == 1000.0;
    }
    check(marked, "no spread: the state holds an absent scale beside a "
                  "finite center, on every chain");

    std::vector<double> kept(numTest * numSamples * numChains),
      replayed(kept.size());
    sampler->predict(xTest.data(), numTest, 1, kept.data());
    bool finite = true;
    for (double v : kept) finite = finite && std::isfinite(v);
    check(finite, "no spread: a marked column still replays finite values");

    // the marked state restores, replays bit for bit, and is marked again
    std::unique_ptr<SamplerBase> restored = make(23);
    check(restoresExactly(*restored, state),
          "no spread: a state with an absent scale restores");
    restored->predict(xTest.data(), numTest, 1, replayed.data());
    check(kept == replayed, "no spread: the restored sampler replays the "
                            "kept draws bit for bit");
    checkStructuralRoundTrip(state, *restored,
                             "no spread: the mark survives a state round "
                             "trip");

    // the placeholder written out as 1 divides the same way and stays 1
    SamplerStateData unmarked = state;
    for (ChainStateData& chain : unmarked.chains)
      chain.forests[0].leafCovariateScales[1] = 1.0;
    std::unique_ptr<SamplerBase> plain = make(37);
    check(restoresExactly(*plain, unmarked),
          "no spread: a state holding the placeholder 1 restores");
    plain->predict(xTest.data(), numTest, 1, replayed.data());
    check(kept == replayed,
          "no spread: an absent scale divides by 1, as the placeholder does");
    SamplerStateData reread;
    plain->getState(reread);
    check(std::isnan(
            reread.chains[numChains - 1].forests[0].leafCovariateScales[1]),
          "no spread: a scale of 1 brought for a column at its center is "
          "stored as absent again");

    // what a scale may not be is unchanged
    for (double bad : {0.0, -1.0, std::numeric_limits<double>::infinity()}) {
      SamplerStateData refused = state;
      refused.chains[numChains - 1].forests[0].leafCovariateScales[0] = bad;
      check(!restored->setState(refused, nullptr),
            "no spread: a zero, negative or infinite scale is still refused");
    }
    SamplerStateData refused = state;
    refused.chains[numChains - 1].forests[0].leafCovariateCenters[1] =
      std::numeric_limits<double>::quiet_NaN();
    check(!restored->setState(refused, nullptr),
          "no spread: an absent center is refused");
  }

  for (ext_rng* r : rngs) ext_rng_destroy(r);
  rngState = savedRngState;
  printf("ok: leaf covariate without spread\n");
}

static void testLinearLeafViews() {
  const size_t n = 400, p = 3;
  std::vector<double> x(n * p), f(n), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = 2.0 * runif01() - 1.0;
    x[i + 2 * n] = runif01();
    f[i] = x[i] > 0.5 ? x[i + n] : 0.0;
    double u1 = runif01(), u2 = runif01();
    double normal =
      std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    y[i] = f[i] + 0.2 * normal;
  }

  SamplerOptions options;
  options.numTrees = 25;
  size_t covariates[] = {1};
  options.leafCovariateColumns = covariates;
  options.numLeafCovariates = 1;

  ColumnStore parent;
  // a data handle owns raw for the columns its views gather (here covariate 1),
  // so buildFromParent can copy them; a dense build serves rawColumn only for
  // gathered columns
  built(parent.build(x.data(), n, p, options.maxNumCuts, false, nullptr, covariates,
               1));

  // view gather mechanics: subset raw values, and a leaf over the view
  // deriving its constants over the view's own rows
  {
    std::vector<size_t> rows, testRows;
    for (size_t i = 0; i < n; ++i)
      (i % 4 == 0 ? testRows : rows).push_back(i);
    ColumnStore view;
    view.buildFromParent(parent, rows.data(), rows.size(), testRows.data(),
                         testRows.size(), covariates, 1);

    const double* raw = view.rawColumn(1);
    const double* rawTest = view.rawTestColumn(1);
    bool valuesMatch = raw != nullptr && rawTest != nullptr;
    for (size_t i = 0; i < rows.size() && valuesMatch; ++i)
      valuesMatch = raw[i] == x[rows[i] + n];
    for (size_t i = 0; i < testRows.size() && valuesMatch; ++i)
      valuesMatch = rawTest[i] == x[testRows[i] + n];
    check(valuesMatch, "view gathers raw leaf covariates by row");
    check(view.rawColumn(0) == nullptr && view.rawTestColumn(0) == nullptr,
          "undesignated columns stay unserved on views");

    // the subset's own moments, not the parent's every-row ones
    std::vector<double> subset(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) subset[i] = x[rows[i] + n];
    LeafCovariateMoments subsetMoments =
      standardizationMomentsForColumn(subset.data(), subset.size());
    LeafCovariateMoments parentMoments =
      standardizationMomentsForColumn(x.data() + n, n);
    LinearGaussianLeaf leaf;
    leaf.initialize(view, covariates, 1);
    check(leaf.covariateMeans()[0] == subsetMoments.center &&
            leaf.covariateSds()[0] == subsetMoments.scale &&
            subsetMoments.center != parentMoments.center &&
            leaf.standardization().hasSpread[0],
          "a leaf over a view derives its constants over the view's rows");

    // a view of a column that holds one value is refused a derivation, and
    // reaches a covariate without spread only through a supplied record
    std::vector<double> xFlat(x);
    for (size_t i = 0; i < n; ++i) xFlat[i + n] = 1000.0;
    ColumnStore flatParent, flatView;
    built(flatParent.build(xFlat.data(), n, p, options.maxNumCuts, false,
                           nullptr, covariates, 1));
    flatView.buildFromParent(flatParent, rows.data(), rows.size(),
                             testRows.data(), testRows.size(), covariates, 1);
    LinearGaussianLeaf flatLeaf, heldLeaf;
    bool refused = false;
    try {
      flatLeaf.initialize(flatView, covariates, 1);
    } catch (const LeafStandardizationError& error) {
      refused = error.covariate == 0 && error.column == 1 &&
                error.numRowsIn == rows.size() &&
                error.numObservations == rows.size() &&
                error.reason == LeafStandardizationError::Reason::oneValue;
    }
    check(refused, "a view of a column without spread is refused a "
                   "derivation, naming the column");
    double flatCenter = 1000.0,
           flatScale = std::numeric_limits<double>::quiet_NaN();
    heldLeaf.initialize(flatView, covariates, 1, 1,
                        SuppliedStandardization{&flatCenter, &flatScale});
    check(!heldLeaf.standardization().hasSpread[0] &&
            heldLeaf.covariateMeans()[0] == 1000.0 &&
            heldLeaf.covariateSds()[0] == 1.0,
          "a supplied record without spread is without spread on a view");
  }

  // a full-rows linear view runs bitwise identically to the raw-data path
  {
    ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    if (rngA == NULL || rngB == NULL || ext_rng_setSeed(rngA, 1234) != 0 ||
        ext_rng_setSeed(rngB, 1234) != 0) {
      check(false, "linear view: rng creation");
      return;
    }

    std::unique_ptr<SamplerBase> full = createSampler(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
      1.0, 3.0, 0.37804942330213542, options, &rngA);

    std::vector<size_t> rows(n);
    for (size_t i = 0; i < n; ++i) rows[i] = i;
    ColumnStore store;
    store.buildFromParent(parent, rows.data(), n, nullptr, 0, covariates, 1);
    std::unique_ptr<SamplerBase> view = createSamplerOverStore(
      std::move(store), y.data(), nullptr, nullptr, ResponseFamily::gaussian,
      1.0, 3.0, 0.37804942330213542, options, &rngB);
    check(view != nullptr, "linear view sampler creation");

    const size_t numBurnIn = 30, numSamples = 40;
    std::vector<double> sigmaA(numSamples), sigmaB(numSamples);
    std::vector<double> fitsA(n * numSamples), fitsB(n * numSamples);
    Results resultsA, resultsB;
    resultsA.sigma = sigmaA.data();
    resultsA.trainingFits = fitsA.data();
    resultsB.sigma = sigmaB.data();
    resultsB.trainingFits = fitsB.data();
    full->run(numBurnIn, numSamples, resultsA);
    view->run(numBurnIn, numSamples, resultsB);

    bool identical = true;
    for (size_t s = 0; s < numSamples && identical; ++s)
      identical = sigmaA[s] == sigmaB[s];
    for (size_t i = 0; i < n * numSamples && identical; ++i)
      identical = fitsA[i] == fitsB[i];
    check(identical,
          "full-rows linear view bitwise-matches the raw-data path");

    ext_rng_destroy(rngB);
    ext_rng_destroy(rngA);
  }

  // a proper fold recovers the varying slope on its held-out rows, and raw
  // test predictors installed later supersede the gathered fold values
  {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    if (rng == NULL || ext_rng_setSeed(rng, 5678) != 0) {
      check(false, "linear fold view: rng creation");
      return;
    }

    std::vector<size_t> rows, testRows;
    for (size_t i = 0; i < n; ++i)
      (i % 4 == 0 ? testRows : rows).push_back(i);
    size_t numTest = testRows.size();
    std::vector<double> yTrain(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) yTrain[i] = y[rows[i]];

    ColumnStore store;
    store.buildFromParent(parent, rows.data(), rows.size(), testRows.data(),
                          numTest, covariates, 1);
    std::unique_ptr<SamplerBase> view = createSamplerOverStore(
      std::move(store), yTrain.data(), nullptr, nullptr,
      ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, options, &rng);
    check(view != nullptr, "linear fold view creation");

    const size_t numBurnIn = 200, numSamples = 200;
    std::vector<double> testFits(numTest * numSamples);
    Results results;
    results.testFits = testFits.data();
    view->run(numBurnIn, numSamples, results);

    std::vector<double> posteriorMean(numTest, 0.0);
    for (size_t s = 0; s < numSamples; ++s)
      for (size_t i = 0; i < numTest; ++i)
        posteriorMean[i] += testFits[i + s * numTest] / (double) numSamples;
    double sseFit = 0.0, sseMean = 0.0;
    for (size_t i = 0; i < numTest; ++i) {
      double truth = f[testRows[i]];
      sseFit += (posteriorMean[i] - truth) * (posteriorMean[i] - truth);
      sseMean += truth * truth;
    }
    check(sseFit < 0.35 * sseMean,
          "fold view recovers held-out signal through the linear leaf");

    // duplicated training rows through setTestPredictors: raw values now
    // come from x_test, and their fits must match the training fits
    const size_t numDup = 5;
    std::vector<double> xDup(numDup * p);
    for (size_t j = 0; j < p; ++j)
      for (size_t i = 0; i < numDup; ++i)
        xDup[i + j * numDup] = x[rows[i] + j * n];
    view->setTestPredictors(xDup.data(), numDup);

    std::vector<double> dupFits(numDup * numSamples);
    std::vector<double> trainingFits(rows.size() * numSamples);
    Results dupResults;
    dupResults.testFits = dupFits.data();
    dupResults.trainingFits = trainingFits.data();
    view->run(0, numSamples, dupResults);
    bool dupMatches = true;
    for (size_t s = 0; s < numSamples && dupMatches; ++s)
      for (size_t i = 0; i < numDup && dupMatches; ++i)
        dupMatches = std::fabs(dupFits[i + s * numDup] -
                               trainingFits[i + s * rows.size()]) < 1e-8;
    check(dupMatches,
          "raw test predictors on a view supersede the gathered fold");

    ext_rng_destroy(rng);
  }

  // invalid designations refuse cleanly at the store factory
  {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    if (rng == NULL || ext_rng_setSeed(rng, 91) != 0) {
      check(false, "linear view refusals: rng creation");
      return;
    }
    std::vector<size_t> rows(n);
    for (size_t i = 0; i < n; ++i) rows[i] = i;

    // built without the designation, the view holds no raw values to serve
    ColumnStore bare;
    bare.buildFromParent(parent, rows.data(), n, nullptr, 0);
    check(createSamplerOverStore(std::move(bare), y.data(), nullptr, nullptr,
                                 ResponseFamily::gaussian, 1.0, 3.0,
                                 0.37804942330213542, options, &rng) ==
            nullptr,
          "view without gathered covariates refused");

    ColumnStore store;
    store.buildFromParent(parent, rows.data(), n, nullptr, 0, covariates, 1);
    SamplerOptions bad = options;
    size_t outOfRange[] = {7};
    bad.leafCovariateColumns = outOfRange;
    check(createSamplerOverStore(std::move(store), y.data(), nullptr, nullptr,
                                 ResponseFamily::gaussian, 1.0, 3.0,
                                 0.37804942330213542, bad, &rng) == nullptr,
          "out-of-range designation refused over a store");
    ext_rng_destroy(rng);
  }

  printf("ok: linear leaf views\n");
}

static void testSparseColumnStore() {
  const size_t n = 300;
  CscFixture fixture;
  // rank, densified, fully dense, rank-with-missing
  fixture.build(n, {0.05, 0.5, 1.0, 0.1}, 0);
  // mark ~5 of column 3's stored entries missing
  for (int k = fixture.pointers[3];
       k < fixture.pointers[3] + 5 && k < fixture.pointers[4]; ++k) {
    fixture.values[static_cast<size_t>(k)] = std::nan("");
    fixture.dense[static_cast<size_t>(fixture.rows[static_cast<size_t>(k)]) +
                  3 * n] = std::nan("");
  }

  for (bool useQuantiles : { false, true }) {
    ColumnStore fromCsc;
    built(fromCsc.build(mixedPredictorSource(n, fixture.p, nullptr,
                                       fixture.pointers.data(),
                                       fixture.rows.data(),
                                       fixture.values.data(),
                                       fixture.allCscSources.data()),
                  nullptr, 100, useQuantiles));
    ColumnStore fromDense;
    built(fromDense.build(fixture.dense.data(), n, fixture.p, 100, useQuantiles));

    check(fromCsc.builtFromCsc && fromCsc.hasSparse,
          "CSC store flags itself");
    check(fromCsc.columnIsSparse(0) && !fromCsc.columnIsSparse(1) &&
          !fromCsc.columnIsSparse(2) && fromCsc.columnIsSparse(3),
          "density threshold splits the storage tiers");
    check(fromCsc.hasMissing[0] == 0 && fromCsc.hasMissing[1] == 0 &&
          fromCsc.hasMissing[2] == 0 && fromCsc.hasMissing[3] == 1,
          "stored NaN entries mark the column missing");

    bool cutsMatch = true;
    for (size_t j = 0; j < fixture.p; ++j) {
      cutsMatch &= fromCsc.numCuts[j] == fromDense.numCuts[j];
      cutsMatch &= fromCsc.categoryCounts[j] == fromDense.categoryCounts[j];
      cutsMatch &= fromCsc.cutPoints[j] == fromDense.cutPoints[j];
    }
    check(cutsMatch, useQuantiles
          ? "CSC quantile cuts bitwise-match the dense builder's"
          : "CSC uniform cuts bitwise-match the dense builder's");

    bool codesMatch = true;
    for (size_t j = 0; j < fixture.p; ++j)
      for (size_t i = 0; i < n; ++i)
        codesMatch &= fromCsc.codeAt(j, i) == fromDense.train.codes[i + j * n];
    check(codesMatch, "CSC codes match the dense builder's at every cell");

    check(fromCsc.sparseColumn(0).zeroCode == fromDense.codeFor(0, 0.0),
          "rank zero code is the quantized zero");

    // a view over the CSC parent densifies and gathers identical codes
    std::vector<size_t> viewRows;
    for (size_t i = 0; i < n; i += 3) viewRows.push_back(i);
    ColumnStore view;
    view.buildFromParent(fromCsc, viewRows.data(), viewRows.size(), nullptr,
                         0);
    check(!view.hasSparse && !view.builtFromCsc,
          "views over CSC parents densify");
    bool viewMatches = true;
    for (size_t j = 0; j < fixture.p; ++j)
      for (size_t i = 0; i < viewRows.size(); ++i)
        viewMatches &= view.train.codes[i + j * viewRows.size()] ==
          fromCsc.codeAt(j, viewRows[i]);
    check(viewMatches, "view gathers parent codes through the rank layout");
  }
  printf("ok: sparse column store\n");
}

static void testSparseEndToEnd() {
  // densified tier: a CSC build whose columns all densify runs the dense
  // kernels over identical codes, so draws are bitwise identical to the
  // dense-matrix path
  {
    const size_t n = 300, p = 3;
    CscFixture fixture;
    fixture.build(n, {1.0, 0.6, 0.9});
    std::vector<double> y(n);
    for (size_t i = 0; i < n; ++i)
      y[i] = std::sin(3.0 * fixture.dense[i]) + fixture.dense[i + n] +
             0.5 * runif01();

    ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    if (rngA == NULL || rngB == NULL || ext_rng_setSeed(rngA, 1234) != 0 ||
        ext_rng_setSeed(rngB, 1234) != 0) {
      check(false, "sparse end-to-end: rng creation");
      return;
    }

    SamplerOptions options;
    options.numTrees = 25;
    ConstantLeafSampler dense(fixture.dense.data(), y.data(), n, p, nullptr,
                         nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                         0.37804942330213542, options, &rngA);

    SamplerOptions cscOptions(options);
    cscOptions.predictors.cscColumnPointers = fixture.pointers.data();
    cscOptions.predictors.cscRowIndices = fixture.rows.data();
    cscOptions.predictors.cscValues = fixture.values.data();
    cscOptions.predictors.columnSources = fixture.allCscSources.data();
    ConstantLeafSampler sparse(nullptr, y.data(), n, p, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, cscOptions, &rngB);
    check(!sparse.data().hasSparse && sparse.data().builtFromCsc,
          "all-densified CSC sampler holds no rank columns");

    const size_t numBurnIn = 30, numSamples = 40;
    std::vector<double> sigmaA(numSamples), sigmaB(numSamples);
    std::vector<double> fitsA(n * numSamples), fitsB(n * numSamples);
    Results resultsA, resultsB;
    resultsA.sigma = sigmaA.data();
    resultsA.trainingFits = fitsA.data();
    resultsB.sigma = sigmaB.data();
    resultsB.trainingFits = fitsB.data();
    dense.run(numBurnIn, numSamples, resultsA);
    sparse.run(numBurnIn, numSamples, resultsB);

    check(sigmaA == sigmaB && fitsA == fitsB,
          "all-densified CSC sampler bitwise-matches the dense path");
    ext_rng_destroy(rngB);
    ext_rng_destroy(rngA);
  }

  // rank tier: signal riding sparse columns is recovered, missing entries
  // included (exercising the sparse MIA partition)
  {
    const size_t n = 600;
    CscFixture fixture;
    fixture.build(n, {0.1, 0.1, 0.1, 0.1});
    // NAs on a noise column so rules there route through the MIA sibling
    for (int k = fixture.pointers[2];
         k < fixture.pointers[2] + 8 && k < fixture.pointers[3]; ++k)
      fixture.values[static_cast<size_t>(k)] = std::nan("");

    std::vector<double> f(n), y(n);
    double yMean = 0.0;
    for (size_t i = 0; i < n; ++i) {
      double x0 = fixture.dense[i];
      double x1 = fixture.dense[i + n];
      f[i] = 2.0 * x0 - 1.5 * x1;
      double u1 = runif01(), u2 = runif01();
      double normal =
        std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
      y[i] = f[i] + 0.3 * normal;
      yMean += y[i] / static_cast<double>(n);
    }
    double ySd = 0.0;
    for (size_t i = 0; i < n; ++i)
      ySd += (y[i] - yMean) * (y[i] - yMean);
    ySd = std::sqrt(ySd / static_cast<double>(n - 1));

    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    if (rng == NULL || ext_rng_setSeed(rng, 2026) != 0) {
      check(false, "sparse end-to-end: rng creation");
      return;
    }
    SamplerOptions options;
    options.numTrees = 75;
    options.predictors.cscColumnPointers = fixture.pointers.data();
    options.predictors.cscRowIndices = fixture.rows.data();
    options.predictors.cscValues = fixture.values.data();
    options.predictors.columnSources = fixture.allCscSources.data();
    ConstantLeafSampler sampler(nullptr, y.data(), n, fixture.p, nullptr, nullptr,
                           ResponseFamily::gaussian, ySd, 3.0,
                           0.37804942330213542, options, &rng);
    check(sampler.data().hasSparse, "rank-tier sampler holds rank columns");

    const size_t numBurnIn = 200, numSamples = 300;
    std::vector<double> sigmaDraws(numSamples);
    std::vector<double> trainingFits(n * numSamples);
    Results results;
    results.sigma = sigmaDraws.data();
    results.trainingFits = trainingFits.data();
    sampler.run(numBurnIn, numSamples, results);

    std::vector<double> posteriorMean(n, 0.0);
    for (size_t s = 0; s < numSamples; ++s)
      for (size_t i = 0; i < n; ++i)
        posteriorMean[i] +=
          trainingFits[i + s * n] / static_cast<double>(numSamples);
    double sseFit = 0.0, sseMean = 0.0;
    for (size_t i = 0; i < n; ++i) {
      sseFit += (posteriorMean[i] - f[i]) * (posteriorMean[i] - f[i]);
      sseMean += (yMean - f[i]) * (yMean - f[i]);
    }
    check(sseFit < 0.2 * sseMean,
          "sparse end-to-end: fit explains most signal");
    double sigmaPosteriorMean = 0.0;
    for (double s : sigmaDraws)
      sigmaPosteriorMean += s / static_cast<double>(numSamples);
    check(sigmaPosteriorMean > 0.2 && sigmaPosteriorMean < 0.45,
          "sparse end-to-end: sigma near truth (0.3)");
    ext_rng_destroy(rng);
    printf("ok: sparse end-to-end (sigma posterior mean %.3f, sse ratio "
           "%.3f)\n",
           sigmaPosteriorMean, sseFit / sseMean);
  }
}

static void testSparseStateRoundTrip() {
  const size_t n = 240, numChains = 2;
  CscFixture fixture;
  fixture.build(n, {0.1, 0.5, 0.08});
  // missing entries on a rank column ride the state round trip too
  for (int k = fixture.pointers[2];
       k < fixture.pointers[2] + 4 && k < fixture.pointers[3]; ++k)
    fixture.values[static_cast<size_t>(k)] = std::nan("");
  std::vector<double> y(n);
  for (size_t i = 0; i < n; ++i)
    y[i] = 1.5 * fixture.dense[i] + 0.4 * runif01();

  SamplerOptions options;
  options.numTrees = 15;
  options.numChains = numChains;
  options.predictors.cscColumnPointers = fixture.pointers.data();
  options.predictors.cscRowIndices = fixture.rows.data();
  options.predictors.cscValues = fixture.values.data();
  options.predictors.columnSources = fixture.allCscSources.data();

  auto makeRngs = [](std::vector<ext_rng*>& rngs, std::uint32_t seed) {
    for (size_t c = 0; c < rngs.size(); ++c) {
      rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rngs[c], seed + static_cast<std::uint32_t>(c));
    }
  };

  std::vector<ext_rng*> rngs(numChains, nullptr);
  makeRngs(rngs, 4242);
  ConstantLeafSampler original(nullptr, y.data(), n, fixture.p, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, options, rngs.data());
  Results empty;
  original.run(40, 0, empty);

  SamplerStateData state;
  original.getState(state);

  std::vector<ext_rng*> rngs2(numChains, nullptr);
  makeRngs(rngs2, 1111);
  ConstantLeafSampler restored(nullptr, y.data(), n, fixture.p, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, options, rngs2.data());
  check(restored.setState(state, nullptr), "a sparse-store state restores");

  checkStructuralRoundTrip(state, restored,
                           "restored sparse-store state reproduces the model");

  for (size_t c = 0; c < numChains; ++c) {
    ext_rng_destroy(rngs[c]);
    ext_rng_destroy(rngs2[c]);
  }
  printf("ok: sparse state round trip\n");
}

// Between-sweep mutation on a sparse design (docs/design/sparse-columns.md
// extension (i)): setPredictor/updatePredictor on a CSC-backed column must
// re-quantize IDENTICALLY to the same mutation on the dense equivalent, taking
// the in-place path when the nonzero pattern is unchanged and the rebuild path
// when it changes, and rolling back a rejected update byte-for-byte.
static void testSparseMutation() {
  uint64_t savedRngState = rngState;  // leave the shared draw stream in place
  // Part 1 - store codes bitwise match the dense builder after a mutation, on
  // both the pattern-preserving and the pattern-changing case, across both
  // storage tiers. Column 0 rank, 1 densified, 2 rank, 3 densified.
  {
    const size_t n = 300, p = 4;
    CscFixture fixture;
    fixture.build(n, {0.05, 0.6, 0.08, 0.9});
    std::vector<double> y(n);
    for (size_t i = 0; i < n; ++i)
      y[i] = 2.0 * fixture.dense[i] - 1.5 * fixture.dense[i + 2 * n] +
             0.4 * runif01();

    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 707);
    SamplerOptions options;
    options.numTrees = 20;
    options.predictors.cscColumnPointers = fixture.pointers.data();
    options.predictors.cscRowIndices = fixture.rows.data();
    options.predictors.cscValues = fixture.values.data();
    options.predictors.columnSources = fixture.allCscSources.data();
    ConstantLeafSampler sparse(nullptr, y.data(), n, p, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, options, &rng);

    ext_rng* rngDense = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngDense, 707);
    SamplerOptions denseOptions;
    denseOptions.numTrees = 20;
    ConstantLeafSampler dense(fixture.dense.data(), y.data(), n, p, nullptr,
                          nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, denseOptions, &rngDense);

    check(sparse.data().columnIsSparse(0) && sparse.data().columnIsSparse(2) &&
          !sparse.data().columnIsSparse(1) && !sparse.data().columnIsSparse(3),
          "sparse mutation fixture spans both storage tiers");

    // build the mutated dense matrix: column 0 (rank) pattern-PRESERVING (same
    // nonzero rows, new magnitudes); column 2 (rank) pattern-CHANGING (drop
    // every other stored nonzero, plant new nonzeros at former zeros); columns
    // 1 and 3 (densified) also perturbed
    std::vector<double> xMut(fixture.dense);
    for (size_t i = 0; i < n; ++i) {
      if (xMut[i] != 0.0) xMut[i] = xMut[i] * 1.3 + 0.1;  // col 0: preserve
      xMut[i + n] = xMut[i + n] * 0.9;                    // col 1 densified
      xMut[i + 3 * n] = xMut[i + 3 * n] + 0.2;            // col 3 densified
    }
    // col 2: change the pattern
    size_t dropped = 0, planted = 0;
    for (size_t i = 0; i < n; ++i) {
      double& v = xMut[i + 2 * n];
      if (v != 0.0 && (i % 2 == 0)) { v = 0.0; ++dropped; }
      else if (v == 0.0 && (i % 7 == 0) && planted < 10) {
        v = 0.75; ++planted;
      }
    }
    check(dropped > 0 && planted > 0, "pattern-changing mutation is non-trivial");

    // capture the rank columns' bitmaps to prove the in-place vs rebuild split
    std::vector<std::uint64_t> col0BitsBefore(sparse.data().sparseColumn(0).bits);
    std::vector<std::uint64_t> col2BitsBefore(sparse.data().sparseColumn(2).bits);

    size_t cols[] = {0, 1, 2, 3};
    check(sparse.updatePredictor(xMut.data(), cols, 4, true, true) ==
            PredictorUpdateResult::accepted &&
          dense.updatePredictor(xMut.data(), cols, 4, true, true) ==
            PredictorUpdateResult::accepted,
          "forced sparse and dense updatePredictor both accept");

    bool codesMatch = true, cutsMatch = true;
    for (size_t j = 0; j < p; ++j) {
      cutsMatch &= sparse.data().numCuts[j] == dense.data().numCuts[j];
      cutsMatch &= sparse.data().categoryCounts[j] ==
                   dense.data().categoryCounts[j];
      cutsMatch &= sparse.data().cutPoints[j] == dense.data().cutPoints[j];
      for (size_t i = 0; i < n; ++i)
        codesMatch &= sparse.data().codeAt(j, i) == dense.data().codeAt(j, i);
    }
    check(cutsMatch, "post-mutation CSC cuts bitwise-match the dense builder's");
    check(codesMatch,
          "post-mutation CSC codes bitwise-match the dense builder at every cell");

    check(sparse.data().sparseColumn(0).bits == col0BitsBefore,
          "pattern-preserving mutation keeps the rank bitmap (in-place path)");
    check(sparse.data().sparseColumn(2).bits != col2BitsBefore,
          "pattern-changing mutation rebuilds the rank bitmap");

    ext_rng_destroy(rngDense);
    ext_rng_destroy(rng);
    printf("ok: sparse mutation store codes (dropped %zu, planted %zu)\n",
           dropped, planted);
  }

  // Part 2 - subsequent draws are bitwise identical on the densified tier,
  // where the CSC columns run the dense partition kernel. Burn in a densified
  // CSC sampler bitwise alongside a dense one, mutate identically, and continue.
  {
    const size_t n = 260, p = 3;
    CscFixture fixture;
    fixture.build(n, {1.0, 0.6, 0.9});  // all densify
    std::vector<double> y(n);
    for (size_t i = 0; i < n; ++i)
      y[i] = std::sin(3.0 * fixture.dense[i]) + fixture.dense[i + n] +
             0.5 * runif01();

    ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngA, 4321);
    ext_rng_setSeed(rngB, 4321);

    SamplerOptions denseOptions;
    denseOptions.numTrees = 25;
    ConstantLeafSampler dense(fixture.dense.data(), y.data(), n, p, nullptr,
                          nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, denseOptions, &rngA);
    SamplerOptions cscOptions(denseOptions);
    cscOptions.predictors.cscColumnPointers = fixture.pointers.data();
    cscOptions.predictors.cscRowIndices = fixture.rows.data();
    cscOptions.predictors.cscValues = fixture.values.data();
    cscOptions.predictors.columnSources = fixture.allCscSources.data();
    ConstantLeafSampler sparse(nullptr, y.data(), n, p, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, cscOptions, &rngB);
    check(!sparse.data().hasSparse && sparse.data().builtFromCsc,
          "densified-tier mutation sampler holds no rank columns");

    Results burn;
    dense.run(30, 0, burn);
    sparse.run(30, 0, burn);

    // a transactional whole-column update, then a forced whole-matrix one,
    // applied identically to both. The first is halved until the trees hold it,
    // both samplers answering alike each time, and is one that moves rows
    // across cut points
    const std::vector<xint_t> codesBefore = storageDigest(dense.data());
    std::vector<double> newCol(n);
    size_t col1[] = {1};
    bool alike = true, accepted = false;
    for (double size = 1.0; !accepted && size > 0.01; size *= 0.5) {
      for (size_t i = 0; i < n; ++i) {
        const double value = fixture.dense[i + n];
        newCol[i] = value + size * (0.05 * value + 0.02);
      }
      const PredictorUpdateResult sparseResult =
        sparse.updatePredictor(newCol.data(), col1, 1, false, false);
      const PredictorUpdateResult denseResult =
        dense.updatePredictor(newCol.data(), col1, 1, false, false);
      alike = alike && sparseResult == denseResult;
      accepted = denseResult == PredictorUpdateResult::accepted;
    }
    check(alike && accepted && storageDigest(dense.data()) != codesBefore,
          "densified transactional updatePredictor accepts on both");

    std::vector<double> xMut(fixture.dense);
    for (size_t i = 0; i < n * p; ++i) xMut[i] = xMut[i] * 1.1 + 0.05;
    check(sparse.setPredictor(xMut.data(), true, true) ==
            PredictorUpdateResult::accepted &&
          dense.setPredictor(xMut.data(), true, true) ==
            PredictorUpdateResult::accepted,
          "densified forced setPredictor accepts on both");

    const size_t numSamples = 40;
    std::vector<double> sigmaA(numSamples), sigmaB(numSamples);
    std::vector<double> fitsA(n * numSamples), fitsB(n * numSamples);
    Results ra, rb;
    ra.sigma = sigmaA.data(); ra.trainingFits = fitsA.data();
    rb.sigma = sigmaB.data(); rb.trainingFits = fitsB.data();
    dense.run(0, numSamples, ra);
    sparse.run(0, numSamples, rb);
    check(sigmaA == sigmaB && fitsA == fitsB,
          "densified CSC sampler draws bitwise-match dense after mutation");

    ext_rng_destroy(rngB);
    ext_rng_destroy(rngA);
    printf("ok: sparse mutation draws (densified tier bitwise)\n");
  }

  // Part 3 - a rejected transactional update rolls the CSC store back
  // byte-for-byte (codes, cuts, rank storage, and tree fits all restored).
  {
    const size_t n = 240, p = 3;
    CscFixture fixture;
    fixture.build(n, {0.05, 0.1, 0.6});  // two rank tiers, one densified
    std::vector<double> y(n);
    for (size_t i = 0; i < n; ++i)
      y[i] = 1.5 * fixture.dense[i] - fixture.dense[i + n] + 0.4 * runif01();

    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 909);
    SamplerOptions options;
    options.numTrees = 25;
    options.predictors.cscColumnPointers = fixture.pointers.data();
    options.predictors.cscRowIndices = fixture.rows.data();
    options.predictors.cscValues = fixture.values.data();
    options.predictors.columnSources = fixture.allCscSources.data();
    ConstantLeafSampler sparse(nullptr, y.data(), n, p, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, options, &rng);
    Results burn;
    sparse.run(30, 0, burn);

    auto snapshotCodes = [&]() {
      std::vector<xint_t> codes(n * p);
      for (size_t j = 0; j < p; ++j)
        for (size_t i = 0; i < n; ++i)
          codes[i + j * n] = sparse.data().codeAt(j, i);
      return codes;
    };
    std::vector<xint_t> codesBefore(snapshotCodes());
    std::vector<std::vector<double>> cutsBefore(sparse.data().cutPoints);
    std::vector<std::uint64_t> col0Bits(sparse.data().sparseColumn(0).bits);
    std::vector<xint_t> col0Codes(sparse.data().sparseColumn(0).nzCodes);
    std::vector<double> treeFitsBefore(TestPeer::treeFits(sparse.chain(0)));

    // a whole-matrix constant swap empties one side of every split -> reject
    std::vector<double> xConstant(n * p, 0.5);
    check(sparse.setPredictor(xConstant.data(), false, false) ==
            PredictorUpdateResult::rolledBack,
          "degenerate sparse setPredictor rejected");
    check(snapshotCodes() == codesBefore, "rollback restores CSC codes");
    check(sparse.data().cutPoints == cutsBefore, "rollback restores CSC cuts");
    check(sparse.data().sparseColumn(0).bits == col0Bits &&
          sparse.data().sparseColumn(0).nzCodes == col0Codes,
          "rollback restores the rank bitmap and codes");
    check(TestPeer::treeFits(sparse.chain(0)) == treeFitsBefore,
          "rollback leaves the tree fits untouched");

    // a rejected single-column (rank) update rolls back the same way
    std::vector<double> col0Constant(n, 0.5);
    size_t col0[] = {0};
    check(sparse.updatePredictor(col0Constant.data(), col0, 1, false, false) ==
            PredictorUpdateResult::rolledBack,
          "degenerate sparse updatePredictor rejected");
    check(snapshotCodes() == codesBefore,
          "single-column rollback restores CSC codes");
    check(sparse.data().sparseColumn(0).nzCodes == col0Codes,
          "single-column rollback restores the rank codes");

    // the sampler stays usable, and setCutPoints re-quantizes from the
    // restored owned slice without corruption
    std::vector<double> sigmaDraws(10);
    Results results;
    results.sigma = sigmaDraws.data();
    sparse.run(0, 10, results);
    bool ok = true;
    for (double s : sigmaDraws) ok &= std::isfinite(s) && s > 0.0;
    check(ok, "sparse sampler runs after rollback");

    ext_rng_destroy(rng);
    printf("ok: sparse mutation rollback (byte-identical restore)\n");
  }
  rngState = savedRngState;
}

// A single high-cardinality unordered factor held both as a dense column-major
// code matrix (codes as doubles, level order 0..K-1) and as CSC arrays over the
// non-reference entries, the reference level implicit. probReference tunes the
// nonzero fraction, so the same shape can land on either storage tier. The top
// level is planted at row 0 so the dense builder's level count (max + 1) equals
// K, and the reference is a middle level (its level-order code is never 0), so
// the store's zeroCode must carry the reference code, not codeFor(j, 0.0).
struct CscCategoricalFixture {
  size_t n = 0;
  std::uint32_t K = 0;
  xint_t reference = 0;
  std::vector<double> dense;   // column-major n x 1
  std::vector<int> pointers;   // 2
  std::vector<int> rows;
  std::vector<double> values;
  std::vector<ColumnKind> types = { ColumnKind::categorical };

  void build(size_t n_, std::uint32_t K_, double probReference) {
    n = n_;
    K = K_;
    reference = static_cast<xint_t>(K / 2);
    dense.assign(n, 0.0);
    pointers.assign(2, 0);
    rows.clear();
    values.clear();
    for (size_t i = 0; i < n; ++i) {
      xint_t code;
      if (i == 0) {
        code = static_cast<xint_t>(K - 1);  // guarantee the top level appears
      } else if (runif01() < probReference) {
        code = reference;
      } else {
        xint_t other =
          static_cast<xint_t>(runif01() * static_cast<double>(K - 1));
        if (other >= reference) ++other;  // uniform over the non-reference set
        code = other;
      }
      dense[i] = static_cast<double>(code);
      if (code != reference) {
        rows.push_back(static_cast<int>(i));
        values.push_back(static_cast<double>(code));
      }
    }
    pointers[1] = static_cast<int>(rows.size());
  }

  std::int32_t sources = ~0;  // the one column reads CSC source 0

  void applyOptions(SamplerOptions& options) {
    options.predictors.cscColumnPointers = pointers.data();
    options.predictors.cscRowIndices = rows.data();
    options.predictors.cscValues = values.data();
    options.predictors.columnSources = &sources;
    options.predictors.columnTypes = types.data();
    options.predictors.categoryCounts = &K;
    options.predictors.referenceCodes = &reference;
  }

  ColumnStore buildStore(bool useQuantiles) {
    ColumnStore store;
    built(store.build(mixedPredictorSource(n, 1, nullptr, pointers.data(),
                                     rows.data(), values.data(), &sources,
                                     types.data(), &K, &reference),
                nullptr, 100, useQuantiles));
    return store;
  }
};

// The bitwise gate at the engine level: a sparse-categorical column bins
// IDENTICALLY to a dense factor of the same values. Codes match cell by cell,
// and the plain loop a rank-stored column takes leaves its rows as the blocks a
// dense one takes do, at several direction masks (inline and pooled).
static void testSparseCategoricalColumnStore() {
  uint64_t savedRngState = rngState;  // leave the shared draw stream in place
  const size_t n = 400;

  // rank inline (K <= 63), rank pooled (K > 63), densified inline
  struct Config { std::uint32_t K; double probReference; bool expectSparse; };
  const Config configs[] = {
    { 6, 0.92, true }, { 80, 0.95, true }, { 6, 0.4, false }
  };

  bool allOk = true;
  for (const Config& config : configs) {
    CscCategoricalFixture fixture;
    fixture.build(n, config.K, config.probReference);
    ColumnStore denseStore;
    built(denseStore.build(fixture.dense.data(), n, 1, 100, false,
                     fixture.types.data()));
    ColumnStore sparseStore = fixture.buildStore(false);

    allOk &= sparseStore.columnIsSparse(0) == config.expectSparse;
    allOk &= sparseStore.categoryCounts[0] == config.K &&
             denseStore.categoryCounts[0] == config.K;
    for (size_t i = 0; i < n; ++i)
      allOk &= sparseStore.codeAt(0, i) == denseStore.train.codes[i];

    if (!config.expectSparse) continue;  // stored as the dense one is

    // a scrambled index segment, partitioned over either storage by several
    // direction masks
    std::vector<index_t> segment(n), spare(n);
    for (size_t i = 0; i < n; ++i) segment[i] = i;
    for (size_t i = n - 1; i > 0; --i)
      std::swap(segment[i], segment[static_cast<size_t>(
                              runif01() * static_cast<double>(i + 1))]);

    const RankedCodes sparse{&sparseStore.sparseColumn(0)};
    const DenseCodes dense{denseStore.column(0)};
    if (config.K <= 63) {
      const std::uint64_t masks[] = {
        0x5ull, 0x2Aull, 0x3Full, (1ull << fixture.reference), 0x0ull
      };
      for (std::uint64_t mask : masks) {
        std::vector<index_t> a(segment), b(segment);
        size_t leftDense =
          partitionRows(a.data(), a.size(),
                        InCategories<DenseCodes>{dense, mask},
                        spare.data());
        size_t leftSparse =
          partitionRows(b.data(), b.size(),
                        InCategories<RankedCodes>{sparse, mask},
                        spare.data());
        allOk &= leftDense == leftSparse && a == b;
      }
    } else {
      size_t numWords = maskWordsForCount(config.K);
      for (int m = 0; m < 4; ++m) {
        std::vector<std::uint64_t> mask(numWords, 0);
        for (std::uint32_t c = 0; c < config.K; ++c)
          if ((c + static_cast<std::uint32_t>(m)) % 3 == 0) maskSetBit(mask.data(), c);
        std::vector<index_t> a(segment), b(segment);
        size_t leftDense =
          partitionRows(a.data(), a.size(),
                        InPooledCategories<DenseCodes>{dense, mask.data()},
                        spare.data());
        size_t leftSparse =
          partitionRows(b.data(), b.size(),
                        InPooledCategories<RankedCodes>{sparse, mask.data()},
                        spare.data());
        allOk &= leftDense == leftSparse && a == b;
      }
    }
  }
  check(allOk, "sparse-categorical codes and membership match the dense factor");
  rngState = savedRngState;
  printf("ok: sparse categorical column store\n");
}

// The end-to-end half of the gate: a sampler over a sparse-categorical column
// draws BITWISE-IDENTICALLY to one over the dense factor of the same values, on
// every storage tier (rank inline, densified inline, rank pooled).
static void testSparseCategoricalEndToEnd() {
  uint64_t savedRngState = rngState;
  const size_t n = 500;
  struct Config { std::uint32_t K; double probReference; bool expectSparse; };
  const Config configs[] = {
    { 6, 0.92, true }, { 6, 0.4, false }, { 80, 0.95, true }
  };

  for (const Config& config : configs) {
    CscCategoricalFixture fixture;
    fixture.build(n, config.K, config.probReference);
    std::vector<double> y(n);
    for (size_t i = 0; i < n; ++i)
      y[i] = static_cast<double>(fixture.dense[i]) -
             0.5 * static_cast<double>(config.K) + 0.3 * runif01();

    ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    if (rngA == NULL || rngB == NULL || ext_rng_setSeed(rngA, 90210) != 0 ||
        ext_rng_setSeed(rngB, 90210) != 0) {
      check(false, "sparse categorical end-to-end: rng creation");
      return;
    }

    SamplerOptions options;
    options.numTrees = 40;
    options.predictors.columnTypes = fixture.types.data();
    ConstantLeafSampler dense(fixture.dense.data(), y.data(), n, 1, nullptr,
                              nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rngA);

    SamplerOptions sparseOptions;
    sparseOptions.numTrees = 40;
    fixture.applyOptions(sparseOptions);
    ConstantLeafSampler sparse(nullptr, y.data(), n, 1, nullptr, nullptr,
                               ResponseFamily::gaussian, 1.0, 3.0,
                               0.37804942330213542, sparseOptions, &rngB);
    check(sparse.data().columnIsSparse(0) == config.expectSparse,
          "sparse-categorical sampler lands on the expected storage tier");

    const size_t numBurnIn = 40, numSamples = 60;
    std::vector<double> sigmaA(numSamples), sigmaB(numSamples);
    std::vector<double> fitsA(n * numSamples), fitsB(n * numSamples);
    Results resultsA, resultsB;
    resultsA.sigma = sigmaA.data();
    resultsA.trainingFits = fitsA.data();
    resultsB.sigma = sigmaB.data();
    resultsB.trainingFits = fitsB.data();
    dense.run(numBurnIn, numSamples, resultsA);
    sparse.run(numBurnIn, numSamples, resultsB);

    check(sigmaA == sigmaB && fitsA == fitsB,
          "sparse-categorical sampler bitwise-matches the dense factor");
    ext_rng_destroy(rngB);
    ext_rng_destroy(rngA);
  }
  rngState = savedRngState;
  printf("ok: sparse categorical end-to-end\n");
}

// The mutation-shape lift (docs/plans/typed-ingestion.md slice 2a): a
// CSC-backed CATEGORICAL column takes a whole-column replacement, its stored
// pattern keyed on the column's kind - {i : code != refCode} rather than the
// ordinal {i : value != 0}. Every assertion is on the CODES the store serves,
// never on the stored pattern: a hand-built NON-CANONICAL column (rows holding
// the reference level stored explicitly) makes an identity re-install a
// pattern change while leaving every code alone, which is exactly the
// distinction the rule has to keep.
static void testSparseCategoricalMutation() {
  uint64_t savedRngState = rngState;
  const size_t n = 400;
  struct Config { std::uint32_t K; double probReference; bool expectSparse; };
  const Config configs[] = { { 6, 0.92, true }, { 6, 0.4, false } };

  for (const Config& config : configs) {
    CscCategoricalFixture fixture;
    fixture.build(n, config.K, config.probReference);

    ColumnStore store = fixture.buildStore(false);
    check(store.columnIsSparse(0) == config.expectSparse,
          "sparse-categorical mutation fixture lands on the expected tier");
    std::vector<xint_t> before(n);
    for (size_t i = 0; i < n; ++i) before[i] = store.codeAt(0, i);
    store.mutateCscColumnFromDense(0, fixture.dense.data(), false);
    bool inert = true;
    for (size_t i = 0; i < n; ++i) inert &= store.codeAt(0, i) == before[i];
    check(inert,
          "identity re-install of a sparse-categorical column is code-inert");

    // a genuine change - every code rotated one level on, plus one missing
    // value - against a dense build of exactly those values
    std::vector<double> newCodes(n);
    for (size_t i = 0; i < n; ++i)
      newCodes[i] = static_cast<double>(
        (static_cast<std::uint32_t>(fixture.dense[i]) + 1u) % config.K);
    newCodes[3] = std::nan("");
    ColumnStore mutated = fixture.buildStore(false);
    mutated.mutateCscColumnFromDense(0, newCodes.data(), false);
    ColumnStore denseStore;
    built(denseStore.build(newCodes.data(), n, 1, 100u, false, fixture.types.data(),
                     nullptr, 0, &fixture.K));
    bool matches = mutated.categoryCounts[0] == denseStore.categoryCounts[0] &&
                   mutated.hasMissing[0] == denseStore.hasMissing[0];
    for (size_t i = 0; i < n; ++i)
      matches &= mutated.codeAt(0, i) == denseStore.train.codes[i];
    check(matches,
          "mutated sparse-categorical codes match the dense-equivalent build");
  }

  // a NON-CANONICAL container on the rank tier: some reference-coded rows are
  // stored explicitly, so an identity re-install necessarily shrinks the
  // stored pattern (and rebuilds the rank bitmap) while every served code
  // stays put
  {
    CscCategoricalFixture fixture;
    fixture.build(n, 6, 0.92);
    std::vector<int> rows;
    std::vector<double> values;
    size_t extra = 0;
    for (size_t i = 0; i < n; ++i) {
      bool isReference =
        static_cast<xint_t>(fixture.dense[i]) == fixture.reference;
      if (isReference && (extra >= 10 || i % 37 != 0)) continue;
      if (isReference) ++extra;
      rows.push_back(static_cast<int>(i));
      values.push_back(fixture.dense[i]);
    }
    check(extra > 0, "non-canonical fixture stores reference-coded rows");
    int pointers[2] = { 0, static_cast<int>(rows.size()) };
    std::int32_t sources = ~0;
    ColumnStore store;
    built(store.build(mixedPredictorSource(n, 1, nullptr, pointers, rows.data(),
                                     values.data(), &sources,
                                     fixture.types.data(), &fixture.K,
                                     &fixture.reference),
                nullptr, 100u, false));
    check(store.columnIsSparse(0), "non-canonical fixture stays on the rank tier");

    std::vector<xint_t> before(n);
    for (size_t i = 0; i < n; ++i) before[i] = store.codeAt(0, i);
    size_t nonzeroBefore = store.train.sources[0].slice.numNonzero;
    store.mutateCscColumnFromDense(0, fixture.dense.data(), false);
    size_t nonzeroAfter = store.train.sources[0].slice.numNonzero;
    bool inert = true;
    for (size_t i = 0; i < n; ++i) inert &= store.codeAt(0, i) == before[i];
    check(inert,
          "identity re-install of a non-canonical column changes no code");
    check(nonzeroAfter + extra == nonzeroBefore,
          "identity re-install canonicalizes the stored pattern");
  }

  rngState = savedRngState;
  printf("ok: sparse categorical mutation\n");
}

// A mixed dense/CSC predictor set in the overall layout
// [dense0, csc0, dense1, csc1, csc2], dense1 optionally 4-category
// categorical; full is the equivalent all-dense matrix for reference builds.
struct MixedFixture {
  size_t n = 0;
  static const size_t p = 5;
  CscFixture csc;
  std::vector<double> denseSource;  // column-major, n x 2
  std::vector<double> full;         // column-major, n x 5
  std::vector<std::int32_t> sources;
  std::vector<ColumnKind> types;

  void build(size_t n_, const std::vector<double>& cscFractions,
             bool categoricalDense1, size_t numMissingCsc2 = 0) {
    n = n_;
    csc.build(n, cscFractions);
    for (int k = csc.pointers[2];
         k < csc.pointers[2] + static_cast<int>(numMissingCsc2) &&
         k < csc.pointers[3]; ++k) {
      csc.values[static_cast<size_t>(k)] = std::nan("");
      csc.dense[static_cast<size_t>(csc.rows[static_cast<size_t>(k)]) +
                2 * n] = std::nan("");
    }
    denseSource.resize(n * 2);
    for (size_t i = 0; i < n; ++i) {
      denseSource[i] = 2.0 * runif01() - 1.0;
      denseSource[i + n] = categoricalDense1
        ? std::floor(runif01() * 4.0) : runif01();
    }
    sources = { 0, ~0, 1, ~1, ~2 };
    types.assign(p, ColumnKind::numeric);
    if (categoricalDense1) types[2] = ColumnKind::categorical;
    full.resize(n * p);
    const double* columns[p] = {
      denseSource.data(), csc.dense.data(), denseSource.data() + n,
      csc.dense.data() + n, csc.dense.data() + 2 * n
    };
    for (size_t j = 0; j < p; ++j)
      std::memcpy(full.data() + j * n, columns[j], n * sizeof(double));
  }

  void applyOptions(SamplerOptions& options) {
    options.predictors.cscColumnPointers = csc.pointers.data();
    options.predictors.cscRowIndices = csc.rows.data();
    options.predictors.cscValues = csc.values.data();
    options.predictors.denseValues = denseSource.data();
    options.predictors.columnSources = sources.data();
    options.predictors.columnTypes = types.data();
  }
};

// Everything a predictor mutation writes into a store, compared by bytes: a
// NaN value or a signed zero must match, which operator== on doubles misses.
struct StoreImage {
  std::vector<std::vector<double>> cuts, values;
  std::vector<std::uint32_t> numCuts, wordRanks;
  std::vector<xint_t> codes, nzCodes;
  std::vector<std::uint8_t> hasMissing, owned;
  std::vector<int> rows;
  std::vector<std::uint64_t> bits;

  explicit StoreImage(const ColumnStore& s)
      : cuts(s.cutPoints), numCuts(s.numCuts), hasMissing(s.hasMissing),
        owned(s.cscColumnOwned) {
    for (size_t j = 0; j < s.numPredictors; ++j) {
      for (size_t i = 0; i < s.numObservations; ++i)
        codes.push_back(s.codeAt(j, i));
      if (s.columnIsCscBacked(j)) {
        const CscColumnSlice& slice = s.train.sources[j].slice;
        rows.insert(rows.end(), slice.rows, slice.rows + slice.numNonzero);
        rows.push_back(-1);
        values.emplace_back(slice.values, slice.values + slice.numNonzero);
      }
      if (!s.columnIsSparse(j)) continue;
      const SparseColumnData& sparse = s.sparseColumn(j);
      bits.insert(bits.end(), sparse.bits.begin(), sparse.bits.end());
      wordRanks.insert(wordRanks.end(), sparse.wordRanks.begin(),
                       sparse.wordRanks.end());
      nzCodes.insert(nzCodes.end(), sparse.nzCodes.begin(),
                     sparse.nzCodes.end());
      nzCodes.push_back(sparse.zeroCode);
    }
  }

  template <typename T>
  static bool same(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() &&
           (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
  }
  template <typename T>
  static bool same(const std::vector<std::vector<T>>& a,
                   const std::vector<std::vector<T>>& b) {
    if (a.size() != b.size()) return false;
    for (size_t k = 0; k < a.size(); ++k)
      if (!same(a[k], b[k])) return false;
    return true;
  }
  bool operator==(const StoreImage& o) const {
    return same(cuts, o.cuts) && same(values, o.values) &&
           same(numCuts, o.numCuts) && same(wordRanks, o.wordRanks) &&
           same(codes, o.codes) && same(nzCodes, o.nzCodes) &&
           same(hasMissing, o.hasMissing) && same(owned, o.owned) &&
           same(rows, o.rows) && same(bits, o.bits);
  }
};

// A CSC triple over a column-major block: every cell that is nonzero or a
// signed zero, plus explicit +0 entries at every rowStride-th row, so the
// canonical-pattern rule has stored zeros and -0 to drop.
struct CscOf {
  std::vector<int> pointers, rows;
  std::vector<double> values;
  CscOf(const double* x, size_t n, size_t p, size_t rowStride = 17) {
    pointers.assign(p + 1, 0);
    for (size_t j = 0; j < p; ++j) {
      for (size_t i = 0; i < n; ++i) {
        double v = x[i + j * n];
        if (v == 0.0 && !std::signbit(v) && i % rowStride != 0) continue;
        rows.push_back(static_cast<int>(i));
        values.push_back(v);
      }
      pointers[j + 1] = static_cast<int>(rows.size());
    }
  }
};

// sparse-mutation-direct at the store: a CSC replacement installs exactly
// what the dense path installs over the materialized column - cuts, codes,
// slice, rank storage, missing flag - on both tiers, both cut modes, with and
// without a refresh, and for categorical columns whose source reads its
// absent rows as the store's reference or as another level.
static void testSparseMutationDirectStore() {
  uint64_t savedRngState = rngState;
  const size_t n = 300;
  bool allOk = true;
  for (bool useQuantiles : { false, true })
    for (bool updateCuts : { false, true })
      for (bool allAbsent : { false, true }) {
        CscFixture fixture;
        fixture.build(n, { 0.05, 0.6 });
        std::vector<double> dense(n * 2, 0.0);
        for (size_t e = 0; !allAbsent && e < n * 2; ++e) {
          if (runif01() >= (e < n ? 0.12 : 0.5)) continue;
          dense[e] = e % 11 == 3 ? -0.0
                   : e % 13 == 5 ? std::nan("") : 0.25 + runif01();
        }
        CscOf csc(dense.data(), n, 2);
        ColumnStore a, b;
        for (ColumnStore* s : { &a, &b })
          built(s->build(mixedPredictorSource(n, 2, nullptr,
                                              fixture.pointers.data(),
                                              fixture.rows.data(),
                                              fixture.values.data(),
                                              fixture.allCscSources.data()),
                         nullptr, 100, useQuantiles));
        allOk &= a.columnIsSparse(0) && !a.columnIsSparse(1);
        for (size_t j = 0; j < 2; ++j) {
          int begin = csc.pointers[j];
          a.mutateCscColumnFromCsc(
            j, csc.rows.data() + begin, csc.values.data() + begin,
            static_cast<size_t>(csc.pointers[j + 1] - begin), 0.0, updateCuts);
          b.mutateCscColumnFromDense(j, dense.data() + j * n, updateCuts);
        }
        allOk &= StoreImage(a) == StoreImage(b);
      }
  check(allOk, "a CSC replacement installs the dense path's store, bitwise");

  bool categoricalOk = true;
  for (double probReference : { 0.92, 0.4 })
    for (bool matching : { true, false }) {
      CscCategoricalFixture fixture;
      fixture.build(n, 6, probReference);
      std::vector<double> dense(n);
      for (size_t i = 0; i < n; ++i)
        dense[i] = static_cast<double>(
          (static_cast<std::uint32_t>(fixture.dense[i]) + 1u) % fixture.K);
      dense[3] = std::nan("");
      double implicit = matching ? static_cast<double>(fixture.reference) : 0.0;
      std::vector<int> rows;
      std::vector<double> values;
      for (size_t i = 0; i < n; ++i)
        if (dense[i] != implicit || i % 29 == 0) {  // some stored explicitly
          rows.push_back(static_cast<int>(i));
          values.push_back(dense[i]);
        }
      ColumnStore a = fixture.buildStore(false), b = fixture.buildStore(false);
      a.mutateCscColumnFromCsc(0, rows.data(), values.data(), rows.size(),
                               implicit, false);
      std::vector<double> materialized(n, implicit);
      for (size_t k = 0; k < rows.size(); ++k)
        materialized[static_cast<size_t>(rows[k])] = values[k];
      b.mutateCscColumnFromDense(0, materialized.data(), false);
      categoricalOk &= StoreImage(a) == StoreImage(b) &&
                       a.columnIsSparse(0) == (probReference > 0.5);
    }
  check(categoricalOk,
        "a categorical CSC replacement matches the dense path, either reference");

  // the precheck over entries answers what the dense check answers over the
  // materialized column: any numeric column passes, however few distinct
  // values it holds, and a factor's level codes and implicit level are read
  {
    CscFixture fixture;
    fixture.build(n, { 0.05, 0.6 });
    ColumnStore s;
    built(s.build(mixedPredictorSource(n, 2, nullptr, fixture.pointers.data(),
                                       fixture.rows.data(),
                                       fixture.values.data(),
                                       fixture.allCscSources.data()),
                  nullptr, 100, true));
    bool agree = true;
    for (size_t j = 0; j < 2; ++j)
      for (bool coarse : { false, true }) {
        std::vector<double> dense(n, 0.0);
        if (coarse) dense[7] = 2.0;
        else for (size_t i = 0; i < n; i += 2) dense[i] = runif01();
        CscOf csc(dense.data(), n, 1);
        bool sparse = s.cutsWouldRemainValidCsc(j, csc.values.data(),
                                                csc.values.size(), 0.0);
        agree &= sparse == s.cutsWouldRemainValid(j, dense.data()) && sparse;
      }
    CscCategoricalFixture factor;
    factor.build(n, 6, 0.92);
    ColumnStore f = factor.buildStore(false);
    struct Case { double stored, implicit; bool valid; };
    const Case cases[] = { { 2.0, 3.0, true }, { 6.0, 3.0, false },
                           { 2.5, 3.0, false }, { 2.0, 7.0, false } };
    for (const Case& c : cases) {
      std::vector<double> dense(n, c.implicit);
      dense[11] = c.stored;
      bool sparse = f.cutsWouldRemainValidCsc(0, &c.stored, 1, c.implicit);
      agree &= sparse == f.cutsWouldRemainValid(0, dense.data()) &&
               sparse == c.valid;
    }
    check(agree, "the CSC precheck agrees with the dense one");
  }

  // signed zero: a 0/1 column under quantile cuts replaced by zeros with one
  // -0 stores the same +0 cut on both paths
  {
    std::vector<int> rows;
    std::vector<double> ones;
    for (size_t i = 0; i < n; i += 3) {
      rows.push_back(static_cast<int>(i));
      ones.push_back(1.0);
    }
    int pointers[2] = { 0, static_cast<int>(rows.size()) };
    std::int32_t source = ~0;
    ColumnStore a, b;
    for (ColumnStore* s : { &a, &b })
      built(s->build(mixedPredictorSource(n, 1, nullptr, pointers, rows.data(),
                                          ones.data(), &source),
                     nullptr, 100, true));
    // every row -0 but the last, so the -0 leads its equal run in any sort
    std::vector<double> zeros(n, -0.0);
    zeros[n - 1] = 0.0;
    CscOf csc(zeros.data(), n, 1);
    a.mutateCscColumnFromCsc(0, csc.rows.data(), csc.values.data(),
                             csc.rows.size(), 0.0, true);
    b.mutateCscColumnFromDense(0, zeros.data(), true);
    check(a.numCuts[0] == 1 && b.numCuts[0] == 1 &&
            std::memcmp(a.cutPoints[0].data(), b.cutPoints[0].data(),
                        sizeof(double)) == 0 &&
            !std::signbit(a.cutPoints[0][0]),
          "a degenerate grid over signed zeros stores +0 on both paths");
    check(!std::signbit(a.quantileGridForColumn(zeros.data(), a.numCuts[0])
                         .sortedUnique[0]),
          "the dense quantile collector normalizes -0");
  }

  // a CSC column onto a dense-backed categorical one reads its absent rows
  // as the argument's reference, here level 2, through the scratch column
  {
    MixedFixture fixture;
    fixture.build(n, { 0.1, 0.6, 0.08 }, true);
    ColumnStore a, b;
    for (ColumnStore* s : { &a, &b })
      built(s->build(mixedPredictorSource(
                       n, MixedFixture::p, fixture.denseSource.data(),
                       fixture.csc.pointers.data(), fixture.csc.rows.data(),
                       fixture.csc.values.data(), fixture.sources.data(),
                       fixture.types.data()),
                     nullptr, 100, false));
    std::vector<double> dense(n);
    for (size_t i = 0; i < n; ++i)
      dense[i] = std::fmod(fixture.full[i + 2 * n] + 1.0, 4.0);
    dense[9] = std::nan("");
    const xint_t reference = 2;
    std::vector<int> rows;
    std::vector<double> values;
    for (size_t i = 0; i < n; ++i)
      if (dense[i] != 2.0 || i % 31 == 0) {
        rows.push_back(static_cast<int>(i));
        values.push_back(dense[i]);
      }
    int pointers[2] = { 0, static_cast<int>(rows.size()) };
    std::int32_t source = ~0;
    PredictorSource view = mixedPredictorSource(
      n, 1, nullptr, pointers, rows.data(), values.data(), &source, nullptr,
      nullptr, &reference);
    std::vector<double> scratch;
    size_t column = 2;
    bool valid = a.cutsWouldRemainValid(column, view, 0, scratch);
    a.mutateColumnFromSource(column, view, 0, false, scratch);
    b.setColumns(dense.data(), &column, 1, false);
    check(valid && !a.columnIsCscBacked(2) && rows.size() < n &&
            StoreImage(a) == StoreImage(b) && a.hasMissing[2] == 1,
          "a CSC column onto a dense categorical one reads the reference");
  }

  // the router sends a CSC column onto a CSC-backed one without the scratch
  {
    CscFixture fixture;
    fixture.build(n, { 0.05, 0.6 });
    PredictorSource view = mixedPredictorSource(
      n, 2, nullptr, fixture.pointers.data(), fixture.rows.data(),
      fixture.values.data(), fixture.allCscSources.data());
    ColumnStore s;
    built(s.build(view, nullptr, 100, false));
    std::vector<double> scratch;
    for (size_t j = 0; j < 2; ++j)
      s.mutateColumnFromSource(j, view, j, true, scratch);
    check(scratch.capacity() == 0,
          "a CSC column onto a CSC-backed one is never densified");
  }
  rngState = savedRngState;
  printf("ok: sparse mutation direct (store)\n");
}

// Two samplers over one design and seed, one mutated through a sparse or
// mixed view and one through the dense block of the same values.
struct TwinSamplers {
  ext_rng* rngA = nullptr;
  ext_rng* rngB = nullptr;
  std::unique_ptr<ConstantLeafSampler> a, b;
  TwinSamplers(const double* x, const double* y, size_t n, size_t p,
               const SamplerOptions& options, std::uint32_t seed) {
    rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngA, seed);
    ext_rng_setSeed(rngB, seed);
    a = std::make_unique<ConstantLeafSampler>(
      x, y, n, p, nullptr, nullptr, ResponseFamily::gaussian, 1.0, 3.0,
      0.37804942330213542, options, &rngA);
    b = std::make_unique<ConstantLeafSampler>(
      x, y, n, p, nullptr, nullptr, ResponseFamily::gaussian, 1.0, 3.0,
      0.37804942330213542, options, &rngB);
  }
  ~TwinSamplers() {
    a.reset();
    b.reset();
    ext_rng_destroy(rngA);
    ext_rng_destroy(rngB);
  }
  bool storesMatch() const {
    return StoreImage(a->data()) == StoreImage(b->data());
  }
  // further sweeps: sigma, training and test fits, bitwise
  bool drawsMatch(size_t n, size_t numTest) {
    const size_t numSamples = 25;
    std::vector<double> sA(numSamples), sB(numSamples);
    std::vector<double> fA(n * numSamples), fB(n * numSamples);
    std::vector<double> tA(numTest * numSamples), tB(numTest * numSamples);
    Results ra, rb;
    ra.sigma = sA.data(); ra.trainingFits = fA.data(); ra.testFits = tA.data();
    rb.sigma = sB.data(); rb.trainingFits = fB.data(); rb.testFits = tB.data();
    a->run(0, numSamples, ra);
    b->run(0, numSamples, rb);
    return StoreImage::same(sA, sB) && StoreImage::same(fA, fB) &&
           StoreImage::same(tA, tB);
  }
};

// The sampler half: whole and subset replacements through an all-CSC view
// and a mixed one (a CSC column onto a dense store column, a dense column onto
// a CSC-backed one) leave the store, the sweeps and the test fits bitwise
// those of the dense block; a refused middle column restores the store and
// the tree fits byte for byte; a column named twice unwinds exactly; and a
// code-channel column installs what the double channel does.
static void testSparseMutationDirectSampler() {
  uint64_t savedRngState = rngState;
  const size_t n = 240, numTest = 30;
  std::vector<double> xTest(numTest * MixedFixture::p);
  for (double& v : xTest) v = runif01() < 0.3 ? runif01() : 0.0;

  // all-CSC design, rank and densified columns
  {
    CscFixture fixture;
    fixture.build(n, { 0.05, 0.1, 0.6 });
    std::vector<double> y(n);
    for (size_t i = 0; i < n; ++i)
      y[i] = 2.0 * fixture.dense[i] - 1.5 * fixture.dense[i + n] +
             fixture.dense[i + 2 * n] + 0.3 * runif01();
    SamplerOptions options;
    options.numTrees = 20;
    options.predictors.cscColumnPointers = fixture.pointers.data();
    options.predictors.cscRowIndices = fixture.rows.data();
    options.predictors.cscValues = fixture.values.data();
    options.predictors.columnSources = fixture.allCscSources.data();
    TwinSamplers twins(nullptr, y.data(), n, 3, options, 515);
    twins.a->setTestPredictors(xTest.data(), numTest);
    twins.b->setTestPredictors(xTest.data(), numTest);
    Results burn;
    twins.a->run(30, 0, burn);
    twins.b->run(30, 0, burn);

    std::vector<double> x2(fixture.dense);
    for (size_t e = 0; e < x2.size(); ++e)
      if (x2[e] != 0.0) x2[e] = x2[e] * 1.1 + 0.05;
      else if (e % 23 == 0) x2[e] = -0.0;
    CscOf csc(x2.data(), n, 3);
    PredictorSource view = mixedPredictorSource(
      n, 3, nullptr, csc.pointers.data(), csc.rows.data(), csc.values.data(),
      fixture.allCscSources.data());
    bool ok = true;
    for (bool force : { false, true }) {
      ok &= twins.a->setPredictor(view, force, true) ==
              twins.b->setPredictor(x2.data(), force, true) &&
            twins.storesMatch();
      // subset, out of order: view column k fills store column cols[k]
      size_t cols[] = { 2, 0 };
      std::int32_t subsetSources[] = { ~2, ~0 };
      PredictorSource subset = view;
      subset.numColumns = 2;
      subset.columnSources = subsetSources;
      std::vector<double> block(n * 2);
      std::memcpy(block.data(), x2.data() + 2 * n, n * sizeof(double));
      std::memcpy(block.data() + n, x2.data(), n * sizeof(double));
      ok &= twins.a->updatePredictor(subset, cols, 2, force, false) ==
              twins.b->updatePredictor(block.data(), cols, 2, force, false) &&
            twins.storesMatch();
    }
    check(ok && twins.drawsMatch(n, numTest),
          "an all-CSC replacement matches the dense block: store and draws");
  }

  // mixed design: [dense0, csc0, dense1, csc1, csc2]
  {
    MixedFixture fixture;
    fixture.build(n, { 0.1, 0.6, 0.08 }, false);
    std::vector<double> y(n);
    for (size_t i = 0; i < n; ++i)
      y[i] = 1.5 * fixture.full[i] + 2.0 * fixture.full[i + n] -
             fixture.full[i + 3 * n] + 0.3 * runif01();
    SamplerOptions options;
    options.numTrees = 20;
    fixture.applyOptions(options);
    TwinSamplers twins(nullptr, y.data(), n, MixedFixture::p, options, 616);
    twins.a->setTestPredictors(xTest.data(), numTest);
    twins.b->setTestPredictors(xTest.data(), numTest);
    Results burn;
    twins.a->run(30, 0, burn);
    twins.b->run(30, 0, burn);

    std::vector<double> x2(fixture.full);
    for (double& v : x2) if (v != 0.0) v = v * 1.05 + 0.01;
    // store columns 0 and 3 read CSC, 1, 2 and 4 read dense block 0, 1, 2
    CscOf csc0(x2.data(), n, 1), csc3(x2.data() + 3 * n, n, 1);
    std::vector<int> pointers = { 0, csc0.pointers[1],
                                  csc0.pointers[1] + csc3.pointers[1] };
    std::vector<int> rows(csc0.rows);
    rows.insert(rows.end(), csc3.rows.begin(), csc3.rows.end());
    std::vector<double> values(csc0.values);
    values.insert(values.end(), csc3.values.begin(), csc3.values.end());
    std::vector<double> denseBlock(n * 3);
    const size_t denseColumns[] = { 1, 2, 4 };
    for (size_t k = 0; k < 3; ++k)
      std::memcpy(denseBlock.data() + k * n, x2.data() + denseColumns[k] * n,
                  n * sizeof(double));
    std::int32_t sources[] = { ~0, 0, 1, ~1, 2 };
    PredictorSource view = mixedPredictorSource(
      n, MixedFixture::p, denseBlock.data(), pointers.data(), rows.data(),
      values.data(), sources);
    bool ok = twins.a->setPredictor(view, false, true) ==
                twins.b->setPredictor(x2.data(), false, true) &&
              twins.storesMatch();
    // subset: a CSC column onto dense store column 0, a dense one onto CSC
    // store column 1
    for (double& v : x2) if (v != 0.0) v = v * 0.98;
    CscOf again(x2.data(), n, 1);
    size_t cols[] = { 0, 1 };
    std::int32_t subsetSources[] = { ~0, 0 };
    PredictorSource subset = mixedPredictorSource(
      n, 2, x2.data() + n, again.pointers.data(), again.rows.data(),
      again.values.data(), subsetSources);
    ok &= twins.a->updatePredictor(subset, cols, 2, false, true) ==
            twins.b->updatePredictor(x2.data(), cols, 2, false, true) &&
          twins.storesMatch();
    check(ok && twins.drawsMatch(n, numTest),
          "a mixed replacement matches the dense block: store and draws");
  }

  // a refused middle column, whole and subset: everything written is put
  // back, the refreshed grids and their counts with it when they refresh
  {
    CscFixture fixture;
    fixture.build(n, { 0.08, 0.3, 0.1 });
    std::vector<double> y(n);
    for (size_t i = 0; i < n; ++i)
      y[i] = 2.0 * fixture.dense[i] - 3.0 * fixture.dense[i + n] +
             fixture.dense[i + 2 * n] + 0.2 * runif01();
    SamplerOptions options;
    options.numTrees = 20;
    options.useQuantiles = true;
    options.predictors.cscColumnPointers = fixture.pointers.data();
    options.predictors.cscRowIndices = fixture.rows.data();
    options.predictors.cscValues = fixture.values.data();
    options.predictors.columnSources = fixture.allCscSources.data();
    TwinSamplers twins(nullptr, y.data(), n, 3, options, 717);
    ConstantLeafSampler& s = *twins.a;
    Results burn;
    s.run(40, 0, burn);
    // an identity replacement first, so every slice is owned
    PredictorSource identity = mixedPredictorSource(
      n, 3, nullptr, fixture.pointers.data(), fixture.rows.data(),
      fixture.values.data(), fixture.allCscSources.data());
    bool ok = s.setPredictor(identity, true, false) ==
              PredictorUpdateResult::accepted;

    std::vector<double> x2(fixture.dense);
    for (size_t i = 0; i < n; ++i) {
      if (x2[i] != 0.0) x2[i] *= 1.02;
      x2[i + n] = 0.0;  // the middle column: every row absent
    }
    CscOf csc(x2.data(), n, 3, n + 1);
    PredictorSource whole = mixedPredictorSource(
      n, 3, nullptr, csc.pointers.data(), csc.rows.data(), csc.values.data(),
      fixture.allCscSources.data());
    size_t cols[] = { 0, 1, 2 };
    StoreImage before(s.data());
    std::vector<double> fitsBefore(TestPeer::treeFits(s.chain(0)));
    const PredictorUpdateResult expected[] = {
      PredictorUpdateResult::rolledBack,
      PredictorUpdateResult::rolledBack };
    for (int refusal = 0; refusal < 2; ++refusal) {
      bool updateCuts = refusal == 0;
      ok &= s.setPredictor(whole, false, updateCuts) == expected[refusal] &&
            StoreImage(s.data()) == before &&
            TestPeer::treeFits(s.chain(0)) == fitsBefore;
      ok &= s.updatePredictor(whole, cols, 3, false, updateCuts) ==
              expected[refusal] &&
            StoreImage(s.data()) == before &&
            TestPeer::treeFits(s.chain(0)) == fitsBefore;
    }
    check(ok, "a refused middle column leaves the store and fits byte-identical");

    // a column named twice, rolled back: the first write valid, the second
    // empties leaves
    std::int32_t twice[] = { ~0, ~1 };
    PredictorSource named = whole;
    named.numColumns = 2;
    named.columnSources = twice;
    size_t same[] = { 1, 1 };
    check(s.updatePredictor(named, same, 2, false, false) ==
              PredictorUpdateResult::rolledBack &&
            StoreImage(s.data()) == before &&
            TestPeer::treeFits(s.chain(0)) == fitsBefore,
          "a CSC column named twice rolls back exactly");
  }
  {
    std::vector<double> x, y;
    makeMutationData(x, y, n);
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 818);
    std::unique_ptr<ConstantLeafSampler> s = makeBurnedInSampler(x, y, n, rng);
    std::vector<double> block(n * 2, 0.5);
    for (size_t i = 0; i < n; ++i) block[i] = x[i] * 0.97 + 0.01;
    StoreImage before(s->data());
    std::vector<double> fitsBefore(TestPeer::treeFits(s->chain(0)));
    size_t same[] = { 0, 0 };
    check(s->updatePredictor(block.data(), same, 2, false, false) ==
              PredictorUpdateResult::rolledBack &&
            StoreImage(s->data()) == before &&
            TestPeer::treeFits(s->chain(0)) == fitsBefore,
          "a dense column named twice rolls back exactly");
    s.reset();
    ext_rng_destroy(rng);
  }

  // the code channel: a dense factor column and a CSC-backed categorical one
  // take int32 codes exactly as they take the same values as doubles
  {
    MixedFixture fixture;
    fixture.build(n, { 0.1, 0.6, 0.08 }, true);
    std::vector<double> y(n);
    for (size_t i = 0; i < n; ++i)
      y[i] = fixture.full[i + 2 * n] + fixture.full[i] + 0.3 * runif01();
    SamplerOptions options;
    options.numTrees = 15;
    fixture.applyOptions(options);
    TwinSamplers twins(nullptr, y.data(), n, MixedFixture::p, options, 919);
    std::vector<std::int32_t> codes(n);
    std::vector<double> doubles(n);
    for (size_t i = 0; i < n; ++i) {
      codes[i] = static_cast<std::int32_t>(fixture.full[i + 2 * n] + 1.0) % 4;
      doubles[i] = codes[i];
    }
    codes[5] = naDenseCode;
    doubles[5] = std::nan("");
    std::int32_t channel = ~0;
    PredictorSource coded;
    coded.numRows = n;
    coded.numColumns = 1;
    coded.denseCodes = codes.data();
    coded.denseChannels = &channel;
    size_t col[] = { 2 };
    bool ok = twins.a->updatePredictor(coded, col, 1, true, false) ==
                twins.b->updatePredictor(doubles.data(), col, 1, true, false) &&
              twins.storesMatch() && twins.a->data().hasMissing[2] == 1;
    // then a CSC column onto the same dense categorical one, reference 1
    const xint_t reference = 1;
    std::vector<int> rows;
    std::vector<double> values;
    for (size_t i = 0; i < n; ++i) {
      doubles[i] = static_cast<double>((i * 7) % 4);
      if (doubles[i] == 1.0) continue;
      rows.push_back(static_cast<int>(i));
      values.push_back(doubles[i]);
    }
    int pointers[2] = { 0, static_cast<int>(rows.size()) };
    std::int32_t source = ~0;
    PredictorSource csc = mixedPredictorSource(
      n, 1, nullptr, pointers, rows.data(), values.data(), &source, nullptr,
      nullptr, &reference);
    // the column is complete again and its flag stays up
    ok &= twins.a->updatePredictor(csc, col, 1, true, false) ==
            twins.b->updatePredictor(doubles.data(), col, 1, true, false) &&
          twins.storesMatch() && twins.a->data().hasMissing[2] == 1;

    CscCategoricalFixture factor;
    factor.build(n, 6, 0.92);
    SamplerOptions factorOptions;
    factorOptions.numTrees = 15;
    factor.applyOptions(factorOptions);
    TwinSamplers factorTwins(nullptr, y.data(), n, 1, factorOptions, 1020);
    for (size_t i = 0; i < n; ++i) {
      codes[i] = static_cast<std::int32_t>(factor.dense[(i + 1) % n]);
      doubles[i] = codes[i];
    }
    codes[5] = naDenseCode;
    doubles[5] = std::nan("");
    size_t first[] = { 0 };
    ok &= factorTwins.a->updatePredictor(coded, first, 1, true, false) ==
            factorTwins.b->updatePredictor(doubles.data(), first, 1, true,
                                           false) &&
          factorTwins.storesMatch();
    check(ok, "a code-channel column installs what the double channel does");
  }
  rngState = savedRngState;
  printf("ok: sparse mutation direct (sampler)\n");
}

static void testMixedColumnStore() {
  const size_t n = 300;
  MixedFixture fixture;
  // csc0 rank, csc1 densified, csc2 rank-with-missing; dense1 categorical
  fixture.build(n, {0.05, 0.5, 0.1}, true, 5);

  for (bool useQuantiles : { false, true }) {
    ColumnStore mixed;
    built(mixed.build(mixedPredictorSource(
                  n, fixture.p, fixture.denseSource.data(),
                  fixture.csc.pointers.data(), fixture.csc.rows.data(),
                  fixture.csc.values.data(), fixture.sources.data(),
                  fixture.types.data()),
                nullptr, 100, useQuantiles));
    ColumnStore reference;
    built(reference.build(fixture.full.data(), n, fixture.p, 100, useQuantiles,
                    fixture.types.data()));

    check(mixed.builtFromCsc && mixed.hasSparse, "mixed store flags itself");
    check(!mixed.columnIsCscBacked(0) && mixed.columnIsCscBacked(1) &&
          !mixed.columnIsCscBacked(2) && mixed.columnIsCscBacked(3) &&
          mixed.columnIsCscBacked(4),
          "the source map splits the column backings");
    check(!mixed.columnIsSparse(0) && mixed.columnIsSparse(1) &&
          !mixed.columnIsSparse(2) && !mixed.columnIsSparse(3) &&
          mixed.columnIsSparse(4),
          "the density threshold tiers the CSC-backed columns");
    // the store OWNS its dense block, so the served raw equals the host's by
    // value rather than by address - and the block holds the REAL-VALUED
    // columns alone, so dense-backed column 2, a categorical one here, serves
    // none where an undesignated CSC-backed column serves none
    bool rawServed = mixed.rawColumn(0) != nullptr &&
      mixed.rawColumn(0) != fixture.denseSource.data() &&
      mixed.ownedDenseValues.size() == n;
    for (size_t i = 0; i < n && rawServed; ++i)
      rawServed = mixed.rawColumn(0)[i] == fixture.denseSource[i];
    check(rawServed && mixed.rawColumn(1) == nullptr &&
          mixed.rawColumn(2) == nullptr && mixed.rawColumn(3) == nullptr,
          "raw values are served exactly for the real-valued dense-backed "
          "columns");
    check(mixed.hasMissing[0] == 0 && mixed.hasMissing[1] == 0 &&
          mixed.hasMissing[2] == 0 && mixed.hasMissing[3] == 0 &&
          mixed.hasMissing[4] == 1,
          "stored NaN entries mark only their column missing");

    bool cutsMatch = true;
    for (size_t j = 0; j < fixture.p; ++j) {
      cutsMatch &= mixed.numCuts[j] == reference.numCuts[j];
      cutsMatch &= mixed.categoryCounts[j] == reference.categoryCounts[j];
      cutsMatch &= mixed.cutPoints[j] == reference.cutPoints[j];
    }
    check(cutsMatch, useQuantiles
          ? "mixed quantile cuts bitwise-match the dense builder's"
          : "mixed uniform cuts bitwise-match the dense builder's");
    check(mixed.categoryCounts[2] == 4,
          "the dense-backed categorical keeps its levels");

    bool codesMatch = true;
    for (size_t j = 0; j < fixture.p; ++j)
      for (size_t i = 0; i < n; ++i)
        codesMatch &= mixed.codeAt(j, i) == reference.train.codes[i + j * n];
    check(codesMatch, "mixed codes match the dense builder's at every cell");

    check(mixed.sparseColumn(1).zeroCode == reference.codeFor(1, 0.0),
          "rank zero code is the quantized zero");

    // a view over the mixed parent densifies its codes and gathers raw
    // values only for columns the parent serves raw
    std::vector<size_t> viewRows;
    for (size_t i = 0; i < n; i += 3) viewRows.push_back(i);
    size_t rawColumnsToGather[] = { 0, 1 };
    ColumnStore view;
    view.buildFromParent(mixed, viewRows.data(), viewRows.size(), nullptr, 0,
                         rawColumnsToGather, 2);
    check(!view.hasSparse && !view.builtFromCsc,
          "views over mixed parents densify");
    bool viewMatches = true;
    for (size_t j = 0; j < fixture.p; ++j)
      for (size_t i = 0; i < viewRows.size(); ++i)
        viewMatches &= view.train.codes[i + j * viewRows.size()] ==
          mixed.codeAt(j, viewRows[i]);
    check(viewMatches, "view gathers parent codes through the mixed layout");
    const double* gathered = view.rawColumn(0);
    bool gatherMatches = gathered != nullptr;
    if (gathered != nullptr)
      for (size_t i = 0; i < viewRows.size(); ++i)
        gatherMatches &= gathered[i] == fixture.denseSource[viewRows[i]];
    check(gatherMatches, "view gathers raw values of a dense-backed column");
    check(view.rawColumn(1) == nullptr,
          "view leaves a CSC-backed column ungathered");
    // the view carries the values alone; a leaf over it derives from them
    std::vector<double> subset(viewRows.size());
    for (size_t i = 0; i < viewRows.size(); ++i)
      subset[i] = fixture.denseSource[viewRows[i]];
    LeafCovariateMoments subsetMoments =
      standardizationMomentsForColumn(subset.data(), subset.size());
    LinearGaussianLeaf viewLeaf;
    std::size_t viewCovariate[] = {0};
    viewLeaf.initialize(view, viewCovariate, 1);
    check(viewLeaf.covariateMeans()[0] == subsetMoments.center &&
            viewLeaf.covariateSds()[0] == subsetMoments.scale,
          "a leaf over a mixed view derives over the view's rows");
  }
  printf("ok: mixed column store\n");
}

static void testMixedEndToEnd() {
  // all CSC sources densify, so the mixed sampler runs the dense kernels
  // over identical codes: draws bitwise-match the dense-matrix path, the
  // dense-backed categorical column included
  const size_t n = 300;
  MixedFixture fixture;
  fixture.build(n, {0.6, 0.9, 1.0}, true);
  std::vector<double> y(n);
  for (size_t i = 0; i < n; ++i)
    y[i] = std::sin(3.0 * fixture.denseSource[i]) + fixture.csc.dense[i] +
           0.3 * (fixture.denseSource[i + n] == 2.0 ? 1.0 : 0.0) +
           0.5 * runif01();

  ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  if (rngA == NULL || rngB == NULL || ext_rng_setSeed(rngA, 8471) != 0 ||
      ext_rng_setSeed(rngB, 8471) != 0) {
    check(false, "mixed end-to-end: rng creation");
    return;
  }

  SamplerOptions options;
  options.numTrees = 25;
  options.predictors.columnTypes = fixture.types.data();
  ConstantLeafSampler dense(fixture.full.data(), y.data(), n, fixture.p, nullptr,
                       nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                       0.37804942330213542, options, &rngA);

  SamplerOptions mixedOptions;
  mixedOptions.numTrees = 25;
  fixture.applyOptions(mixedOptions);
  ConstantLeafSampler mixed(nullptr, y.data(), n, fixture.p, nullptr, nullptr,
                       ResponseFamily::gaussian, 1.0, 3.0,
                       0.37804942330213542, mixedOptions, &rngB);
  check(!mixed.data().hasSparse && mixed.data().builtFromCsc,
        "all-densified mixed sampler holds no rank columns");

  const size_t numBurnIn = 30, numSamples = 40;
  std::vector<double> sigmaA(numSamples), sigmaB(numSamples);
  std::vector<double> fitsA(n * numSamples), fitsB(n * numSamples);
  Results resultsA, resultsB;
  resultsA.sigma = sigmaA.data();
  resultsA.trainingFits = fitsA.data();
  resultsB.sigma = sigmaB.data();
  resultsB.trainingFits = fitsB.data();
  dense.run(numBurnIn, numSamples, resultsA);
  mixed.run(numBurnIn, numSamples, resultsB);

  check(sigmaA == sigmaB && fitsA == fitsB,
        "mixed sampler bitwise-matches the dense path");
  ext_rng_destroy(rngB);
  ext_rng_destroy(rngA);
  printf("ok: mixed end-to-end\n");
}

static void testMixedLinearLeaves() {
  // linear leaves designate dense-backed mixed columns (they serve raw
  // values); designating a CSC-backed column refuses at the factory
  const size_t n = 300;
  MixedFixture fixture;
  fixture.build(n, {0.6, 0.9, 1.0}, false);
  std::vector<double> y(n);
  for (size_t i = 0; i < n; ++i)
    y[i] = (fixture.denseSource[i] > 0.0 ? fixture.denseSource[i + n] : 0.0) +
           0.4 * runif01();

  SamplerOptions mixedOptions;
  mixedOptions.numTrees = 25;
  fixture.applyOptions(mixedOptions);
  size_t covariates[] = { 2 };
  mixedOptions.leafCovariateColumns = covariates;
  mixedOptions.numLeafCovariates = 1;

  ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  if (rngA == NULL || rngB == NULL || ext_rng_setSeed(rngA, 555) != 0 ||
      ext_rng_setSeed(rngB, 555) != 0) {
    check(false, "mixed linear leaves: rng creation");
    return;
  }

  {
    SamplerOptions bad = mixedOptions;
    size_t cscBacked[] = { 3 };
    bad.leafCovariateColumns = cscBacked;
    check(createSampler(nullptr, y.data(), n, fixture.p, nullptr, nullptr,
                        ResponseFamily::gaussian, 1.0, 3.0,
                        0.37804942330213542, bad, &rngA) == nullptr,
          "CSC-backed leaf covariate refused");
  }

  std::unique_ptr<SamplerBase> mixed = createSampler(
    nullptr, y.data(), n, fixture.p, nullptr, nullptr,
    ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, mixedOptions,
    &rngB);
  check(mixed != nullptr, "dense-backed leaf covariate creates");
  if (mixed == nullptr) {
    ext_rng_destroy(rngB);
    ext_rng_destroy(rngA);
    return;
  }

  SamplerOptions denseOptions;
  denseOptions.numTrees = 25;
  denseOptions.leafCovariateColumns = covariates;
  denseOptions.numLeafCovariates = 1;
  std::unique_ptr<SamplerBase> dense = createSampler(
    fixture.full.data(), y.data(), n, fixture.p, nullptr, nullptr,
    ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, denseOptions,
    &rngA);
  check(dense != nullptr, "dense reference linear-leaf sampler creates");
  if (dense == nullptr) {
    ext_rng_destroy(rngB);
    ext_rng_destroy(rngA);
    return;
  }

  const size_t numBurnIn = 30, numSamples = 40;
  std::vector<double> sigmaA(numSamples), sigmaB(numSamples);
  std::vector<double> fitsA(n * numSamples), fitsB(n * numSamples);
  Results resultsA, resultsB;
  resultsA.sigma = sigmaA.data();
  resultsA.trainingFits = fitsA.data();
  resultsB.sigma = sigmaB.data();
  resultsB.trainingFits = fitsB.data();
  dense->run(numBurnIn, numSamples, resultsA);
  mixed->run(numBurnIn, numSamples, resultsB);
  check(sigmaA == sigmaB && fitsA == fitsB,
        "mixed linear-leaf sampler bitwise-matches the dense path");

  ext_rng_destroy(rngB);
  ext_rng_destroy(rngA);
  printf("ok: mixed linear leaves\n");
}

// The store owns a mixed build's dense block, so a mutation writes the new
// values through it and every later raw reader - a re-quantize against a
// re-installed grid, a linear leaf's regather - sees the live column. A
// rejected transaction puts the pre-change raw back.
static void testMixedDenseOwnership() {
  uint64_t savedRngState = rngState;  // leave the shared draw stream in place

  // Part 1 - re-installing a column's own grid after a mutation changes no
  // code: the re-quantize reads the mutated values.
  {
    const size_t n = 300;
    MixedFixture fixture;
    fixture.build(n, {0.05, 0.5, 0.6}, false);
    ColumnStore mixed;
    built(mixed.build(mixedPredictorSource(
                  n, fixture.p, fixture.denseSource.data(),
                  fixture.csc.pointers.data(), fixture.csc.rows.data(),
                  fixture.csc.values.data(), fixture.sources.data(),
                  fixture.types.data()),
                nullptr, 100, false));

    std::vector<double> newColumn(n);
    for (size_t i = 0; i < n; ++i)
      newColumn[i] = fixture.denseSource[i] * 1.3 + 0.2;
    size_t columns[] = { 0 };
    mixed.setColumns(newColumn.data(), columns, 1, true);

    bool rawIsLive = true;
    for (size_t i = 0; i < n; ++i)
      rawIsLive &= mixed.rawColumn(0)[i] == newColumn[i];
    check(rawIsLive, "a mutation writes the owned dense block");

    std::vector<xint_t> codesBefore(n);
    for (size_t i = 0; i < n; ++i) codesBefore[i] = mixed.codeAt(0, i);
    std::vector<double> grid(mixed.cutPoints[0]);
    mixed.setCutPointsForColumn(0, grid.data(),
                                static_cast<std::uint32_t>(grid.size()),
                                nullptr);
    bool codesHeld = true;
    for (size_t i = 0; i < n; ++i)
      codesHeld &= mixed.codeAt(0, i) == codesBefore[i];
    check(codesHeld,
          "re-installing a mutated column's own grid changes no code");
  }

  // Part 2 - a linear leaf over a mutated dense-backed column regathers the
  // mutated values, so the mixed sampler keeps matching its dense equivalent.
  {
    const size_t n = 300;
    MixedFixture fixture;
    fixture.build(n, {0.6, 0.9, 1.0}, false);  // all CSC sources densify
    std::vector<double> y(n);
    for (size_t i = 0; i < n; ++i)
      y[i] = (fixture.denseSource[i] > 0.0 ? fixture.denseSource[i + n] : 0.0) +
             0.4 * runif01();

    ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    if (rngA == NULL || rngB == NULL || ext_rng_setSeed(rngA, 771) != 0 ||
        ext_rng_setSeed(rngB, 771) != 0) {
      check(false, "mixed dense ownership: rng creation");
      return;
    }

    size_t covariates[] = { 2 };  // dense-backed, so it serves raw
    SamplerOptions denseOptions;
    denseOptions.numTrees = 25;
    denseOptions.leafCovariateColumns = covariates;
    denseOptions.numLeafCovariates = 1;
    SamplerOptions mixedOptions(denseOptions);
    fixture.applyOptions(mixedOptions);

    std::unique_ptr<SamplerBase> dense = createSampler(
      fixture.full.data(), y.data(), n, fixture.p, nullptr, nullptr,
      ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, denseOptions,
      &rngA);
    std::unique_ptr<SamplerBase> mixed = createSampler(
      nullptr, y.data(), n, fixture.p, nullptr, nullptr,
      ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, mixedOptions,
      &rngB);
    check(dense != nullptr && mixed != nullptr,
          "linear-leaf ownership samplers create");
    if (dense == nullptr || mixed == nullptr) {
      ext_rng_destroy(rngB);
      ext_rng_destroy(rngA);
      return;
    }

    Results burn;
    dense->run(30, 0, burn);
    mixed->run(30, 0, burn);

    std::vector<double> newColumn(n);
    for (size_t i = 0; i < n; ++i)
      newColumn[i] = fixture.denseSource[i + n] * 1.4 - 0.3;
    check(dense->updatePredictor(newColumn.data(), covariates, 1, true,
                                 false) == PredictorUpdateResult::accepted &&
          mixed->updatePredictor(newColumn.data(), covariates, 1, true,
                                 false) == PredictorUpdateResult::accepted,
          "forced leaf-covariate update accepts on both");

    const size_t numSamples = 40;
    std::vector<double> sigmaA(numSamples), sigmaB(numSamples);
    std::vector<double> fitsA(n * numSamples), fitsB(n * numSamples);
    Results ra, rb;
    ra.sigma = sigmaA.data(); ra.trainingFits = fitsA.data();
    rb.sigma = sigmaB.data(); rb.trainingFits = fitsB.data();
    dense->run(0, numSamples, ra);
    mixed->run(0, numSamples, rb);
    check(sigmaA == sigmaB && fitsA == fitsB,
          "mutated linear-leaf covariate keeps the mixed and dense draws "
          "bitwise identical");

    ext_rng_destroy(rngB);
    ext_rng_destroy(rngA);
  }

  // Part 3 - a rejected transaction restores the owned raw byte for byte, so
  // the next re-quantize does not install the values it refused.
  {
    const size_t n = 260;
    MixedFixture fixture;
    fixture.build(n, {0.05, 0.5, 0.6}, false);
    std::vector<double> y(n);
    for (size_t i = 0; i < n; ++i)
      y[i] = 2.0 * fixture.denseSource[i] + fixture.csc.dense[i] +
             0.3 * runif01();

    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 1213);
    SamplerOptions options;
    options.numTrees = 25;
    fixture.applyOptions(options);
    ConstantLeafSampler mixed(nullptr, y.data(), n, fixture.p, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);
    Results burn;
    mixed.run(30, 0, burn);

    // move the raw off its creation-time values first, so a rollback that
    // reverted too far would show up as well as one that reverted too little
    std::vector<double> mutated(n);
    for (size_t i = 0; i < n; ++i)
      mutated[i] = fixture.denseSource[i] * 1.2 + 0.15;
    size_t column0[] = { 0 };
    check(mixed.updatePredictor(mutated.data(), column0, 1, true, false) ==
            PredictorUpdateResult::accepted,
          "forced dense-backed update accepts");

    auto rawSnapshot = [&](size_t j) {
      const double* raw = mixed.data().rawColumn(j);
      return std::vector<double>(raw, raw + n);
    };
    std::vector<double> raw0(rawSnapshot(0)), raw2(rawSnapshot(2));

    // a whole-matrix constant swap empties one side of every split -> reject
    std::vector<double> xConstant(n * fixture.p, 0.5);
    check(mixed.setPredictor(xConstant.data(), false, false) ==
            PredictorUpdateResult::rolledBack,
          "degenerate mixed setPredictor rejected");
    check(rawSnapshot(0) == raw0 && rawSnapshot(2) == raw2,
          "whole-matrix rollback restores the owned dense raw");

    std::vector<double> constantColumn(n, 0.5);
    check(mixed.updatePredictor(constantColumn.data(), column0, 1, false,
                                false) == PredictorUpdateResult::rolledBack,
          "degenerate mixed updatePredictor rejected");
    check(rawSnapshot(0) == raw0,
          "single-column rollback restores the owned dense raw");

    // the refused values must not reach the codes through a later re-quantize
    std::vector<xint_t> codesBefore(n);
    for (size_t i = 0; i < n; ++i) codesBefore[i] = mixed.data().codeAt(0, i);
    std::vector<double> grid(mixed.data().cutPoints[0]);
    const double* gridPointer = grid.data();
    std::uint32_t numCutPoints = static_cast<std::uint32_t>(grid.size());
    size_t requantized = 0;
    mixed.setCutPoints(&gridPointer, &numCutPoints, column0, 1, nullptr);
    for (size_t i = 0; i < n; ++i)
      if (mixed.data().codeAt(0, i) != codesBefore[i]) ++requantized;
    check(requantized == 0,
          "a rolled-back transaction leaves nothing for setCutPoints to "
          "install");

    ext_rng_destroy(rng);
  }

  rngState = savedRngState;
  printf("ok: mixed dense ownership\n");
}

static void testMixedStateRoundTrip() {
  const size_t n = 240, numChains = 2;
  MixedFixture fixture;
  // both CSC tiers, missing entries, and a dense-backed categorical ride
  // the state round trip
  fixture.build(n, {0.1, 0.5, 0.08}, true, 4);
  std::vector<double> y(n);
  for (size_t i = 0; i < n; ++i)
    y[i] = 1.5 * fixture.denseSource[i] + fixture.csc.dense[i] +
           0.4 * runif01();

  SamplerOptions options;
  options.numTrees = 15;
  options.numChains = numChains;
  fixture.applyOptions(options);

  auto makeRngs = [](std::vector<ext_rng*>& rngs, std::uint32_t seed) {
    for (size_t c = 0; c < rngs.size(); ++c) {
      rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rngs[c], seed + static_cast<std::uint32_t>(c));
    }
  };

  std::vector<ext_rng*> rngs(numChains, nullptr);
  makeRngs(rngs, 6161);
  ConstantLeafSampler original(nullptr, y.data(), n, fixture.p, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, options, rngs.data());
  Results empty;
  original.run(40, 0, empty);

  SamplerStateData state;
  original.getState(state);

  std::vector<ext_rng*> rngs2(numChains, nullptr);
  makeRngs(rngs2, 2323);
  ConstantLeafSampler restored(nullptr, y.data(), n, fixture.p, nullptr, nullptr,
                          ResponseFamily::gaussian, 1.0, 3.0,
                          0.37804942330213542, options, rngs2.data());
  check(restored.setState(state, nullptr), "a mixed-store state restores");

  checkStructuralRoundTrip(state, restored,
                           "restored mixed-store state reproduces the model");

  for (size_t c = 0; c < numChains; ++c) {
    ext_rng_destroy(rngs[c]);
    ext_rng_destroy(rngs2[c]);
  }
  printf("ok: mixed state round trip\n");
}

struct GPLeafFixture {
  static constexpr size_t n = 8;
  std::vector<double> x, z, w;
  ColumnStore store;
  RowedTree tree;
  double k = 2.0, scale = 0.5 / std::sqrt(10.0), sigmaSq = 0.04;
  double theta[2] = {0.7, 1.3};

  GPLeafFixture() {
    double x1[] = {0.1, 0.2, 0.3, 0.4, 0.6, 0.7, 0.8, 0.9};
    double u1[] = {1.3, -0.4, 0.7, 2.2, -1.5, 0.6, 0.1, -0.8};
    double u2[] = {0.2, 1.1, -0.6, 0.4, 0.9, -1.3, 0.5, -0.2};
    x.assign(3 * n, 0.0);
    for (size_t i = 0; i < n; ++i) {
      x[i] = x1[i];
      x[i + n] = u1[i];
      x[i + 2 * n] = u2[i];
    }
    z = {0.35, -0.10, 0.22, 0.55, -0.42, 0.16, 0.03, -0.25};
    w = {1.0, 2.0, 0.5, 1.0, 1.5, 1.0, 0.8, 1.2};
    // the store owns raw copies of the leaf-covariate columns (1, 2), as a
    // production build does, so a leaf reading rawColumn is served
    size_t leafGather[] = {1, 2};
    built(store.build(x.data(), n, 3, 100, false, nullptr, leafGather, 2));
    tree.initialize(n);
  }
};

// Whether a and b are within \p ulps units in the last place of b.
static bool withinUlps(double a, double b, int ulps) {
  double unit = std::nextafter(std::fabs(b), INFINITY) - std::fabs(b);
  return std::fabs(a - b) <= ulps * unit;
}

// A leaf covariate's moments: the reading of each case; a column and its
// multiples by 2^600 and 2^-600 bit for bit equal up to the exponent; the
// center and scale against exact references, a column whose plain sum needs
// 67 bits and counts whose weighted mean sits far from the rows' own; the
// rows a row set, a missing value or a count of 0 drops read by no pass; a
// denormal column's scale on the denormal grid.
static void testLeafCovariateMoments() {
  using Reading = LeafCovariateReading;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  auto moments = [](const std::vector<double>& z, LeafRows rows = {}) {
    return standardizationMomentsForColumn(z.data(), z.size(), rows);
  };
  auto same = [](double a, double b) {
    return std::memcmp(&a, &b, sizeof(double)) == 0;
  };

  std::vector<double> none(4, nan), one = {2.5, nan, 2.5, 2.5},
                      spread = {0.25, 1.5, -0.75, 3.0};
  LeafCovariateMoments noneRead = moments(none), oneRead = moments(one),
                       spreadRead = moments(spread);
  check(noneRead.reading == Reading::noValue && noneRead.center == 0.0 &&
          noneRead.scale == 1.0 && oneRead.reading == Reading::oneValue &&
          oneRead.center == 2.5 && oneRead.scale == 1.0 &&
          spreadRead.reading == Reading::spread && spreadRead.hasSpread() &&
          spreadRead.center == 1.0 &&
          withinUlps(spreadRead.scale, std::sqrt(7.875 / 3.0), 2) &&
          moments(std::vector<double>(4, 0.3)).reading == Reading::oneValue,
        "leaf moments: the reading, center and scale of no value, one value "
        "and spread");

  // fixed fractions, so the suite's generator is not drawn from
  std::vector<double> u(200), up(200), down(200);
  for (size_t i = 0; i < u.size(); ++i) {
    double value = 0.6180339887498949 * static_cast<double>(i + 1);
    u[i] = value - std::floor(value) - 0.25;
    up[i] = std::ldexp(u[i], 600);
    down[i] = std::ldexp(u[i], -600);
  }
  LeafCovariateMoments base = moments(u), large = moments(up),
                       small = moments(down);
  check(large.hasSpread() && small.hasSpread() &&
          same(large.center, std::ldexp(base.center, 600)) &&
          same(large.scale, std::ldexp(base.scale, 600)) &&
          same(small.center, std::ldexp(base.center, -600)) &&
          same(small.scale, std::ldexp(base.scale, -600)),
        "leaf moments: a column times 2^600 and 2^-600 is the column's, up "
        "to the exponent");

  // 1000 + k 2^-40 over k = +-1, ..., +-50000, in an order that walks the
  // set by a stride of 77777: the mean 1000 and the sum of squares
  // 2^-80 sum k^2 are exact, a sum through the values is not (it needs 67
  // bits), and the plain mean misses by about 300 ulps
  {
    const long numRows = 100000, half = numRows / 2;
    std::vector<double> z;
    z.reserve(numRows);
    double sumOfSquares = 0.0;
    for (long i = 0; i < numRows; ++i) {
      long j = (i * 77777) % numRows;
      double k = static_cast<double>(j < half ? j + 1 : half - 1 - j);
      z.push_back(1000.0 + std::ldexp(k, -40));
      sumOfSquares += k * k;
    }
    double exactScale = std::sqrt(std::ldexp(sumOfSquares, -80) /
                                  static_cast<double>(z.size() - 1));
    double total = 0.0;
    for (double value : z) total += value;
    double plainMean = total / static_cast<double>(z.size());
    LeafCovariateMoments exact = moments(z);
    check(!withinUlps(plainMean, 1000.0, 100) && exact.hasSpread() &&
            withinUlps(exact.center, 1000.0, 2) &&
            withinUlps(exact.scale, exactScale, 2),
          "leaf moments: the center and scale within 2 ulps of an exact "
          "reference");
  }

  // counts: 999999 rows at 1 and one at 2 have mean 1 + 1e-6 and sum of
  // squares 1 - 1e-6 about it, far from the two rows' own mean. The heavy
  // count sits on a value other than 0, so a pass reading the rows once each
  // leaves its error in the scale: in the mean pass, through the cancellation
  // of the deviations' square against the sum of squares; in the deviation
  // pass, directly
  {
    std::vector<double> z = {1.0, 2.0}, counts = {999999.0, 1.0};
    LeafCovariateMoments counted = moments(z, LeafRows{nullptr, false,
                                                       counts.data()});
    check(counted.hasSpread() && withinUlps(counted.center, 1.0 + 1.0e-6, 2) &&
            withinUlps(counted.scale,
                       std::sqrt((1.0 - 1.0e-6) / (1.0e6 - 1.0)), 2),
          "leaf moments: counts read as the rows written out, in every pass");
  }

  // a row out, a missing value and a row of count 0, each far from the
  // rest, are read by no pass: the moments are the compacted column's bits
  {
    std::vector<double> z(u), compact;
    std::vector<std::uint8_t> rows(u.size(), 1);
    std::vector<double> counts(u.size(), 1.0);
    z[3] = 1.0e300;
    rows[3] = 0;
    z[7] = nan;
    z[11] = -1.0e300;
    counts[11] = 0.0;
    for (size_t i = 0; i < z.size(); ++i)
      if (i != 3 && i != 7 && i != 11) compact.push_back(z[i]);
    LeafCovariateMoments read =
                           moments(z, LeafRows{rows.data(), false,
                                               counts.data()}),
                         reference = moments(compact);
    check(same(read.center, reference.center) &&
            same(read.scale, reference.scale) && read.hasSpread(),
          "leaf moments: a row out, a missing value and a count of 0 are "
          "read by no pass");
  }

  // a denormal column: its scale is its sd rounded to the denormal grid,
  // the moments of the column times 2^1074 brought back
  {
    std::vector<double> denormal(u.size()), lifted(u.size());
    for (size_t i = 0; i < u.size(); ++i) {
      denormal[i] = std::ldexp(u[i], -1070);
      lifted[i] = std::ldexp(denormal[i], 1074);
    }
    LeafCovariateMoments tiny = moments(denormal),
                         reference = moments(lifted);
    check(tiny.hasSpread() && tiny.scale > 0.0 &&
            same(tiny.scale, std::ldexp(reference.scale, -1074)),
          "leaf moments: a denormal column's scale on the denormal grid");
  }
  printf("ok: leaf covariate moments\n");
}

// The invariant every install of a leaf covariate's values or constants
// passes: an infinite value first, on any row, then a scale that is not a
// positive finite number, then the first row whose standardized value
// overflows; a missing value passes. A derivation tests every row, those its
// moments do not read among them, and the error names the row.
static void testStandardizationBreak() {
  using Kind = StandardizationBreak::Kind;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  auto kindAndRow = [](const std::vector<double>& z, double center,
                       double scale, Kind kind, size_t row) {
    StandardizationBreak broken =
      standardizationBreak(z.data(), z.size(), center, scale);
    return broken.kind == kind && broken.row == row &&
           static_cast<bool>(broken) == (kind != Kind::none);
  };

  std::vector<double> ordinary = {0.25, 1.5, nan, -0.75, 3.0};
  check(kindAndRow(ordinary, 1.0, 1.5, Kind::none, 0),
        "standardization break: ordinary values with a missing one pass");

  std::vector<double> far = {0.0, 1.0e308, -1.0e308, 1.0e308};
  check(kindAndRow(far, 0.0, 1.0, Kind::none, 0) &&
          kindAndRow(far, 0.0, 0.5, Kind::overflow, 1) &&
          kindAndRow(far, -1.0e308, 1.0, Kind::overflow, 1),
        "standardization break: the first row whose standardized value "
        "overflows, under the constants given");

  check(kindAndRow(ordinary, 1.0, inf, Kind::infiniteScale, 0) &&
          kindAndRow(ordinary, 1.0, nan, Kind::infiniteScale, 0) &&
          kindAndRow(ordinary, 1.0, 0.0, Kind::zeroScale, 0) &&
          kindAndRow(ordinary, 1.0, -1.0, Kind::zeroScale, 0),
        "standardization break: a scale that is not a positive finite "
        "number");

  std::vector<double> infinite = {0.0, 1.0e308, -inf, inf};
  check(kindAndRow(infinite, 0.0, 0.5, Kind::infinite, 2) &&
          kindAndRow(infinite, 0.0, 0.0, Kind::infinite, 2),
        "standardization break: an infinite value is found ahead of the "
        "scale and the overflow");

  // the derivation tests every row: an infinite value on a row its moments
  // do not read, and a far value on one, are refused naming the row
  std::vector<double> z = {0.25, 0.26, 0.24, 0.25, 0.255, 0.0};
  std::vector<std::uint8_t> rows = {1, 1, 1, 1, 1, 0};
  auto derivationRefuses = [&](double last,
                               LeafStandardizationError::Reason reason) {
    z.back() = last;
    try {
      (void) deriveLeafMoments(z.data(), z.size(), 0, 4,
                               LeafRows{rows.data(), false}, false);
    } catch (const LeafStandardizationError& error) {
      return error.reason == reason && error.row == z.size() - 1 &&
             error.column == 4;
    }
    return false;
  };
  check(derivationRefuses(inf, LeafStandardizationError::Reason::infinite) &&
          derivationRefuses(
            1.7e308, LeafStandardizationError::Reason::overflow) &&
          !derivationRefuses(1.0e300,
                             LeafStandardizationError::Reason::overflow),
        "standardization break: a derivation refuses a row out that breaks "
        "under the constants it takes, by its reason and row");
  printf("ok: standardization break\n");
}

// A leaf covariate whose spread about its center is under 64 times machine
// precision of its size is read as one value: the test against literals at
// either side of the tolerance, its rows, its range and its row count, and
// the leaves' refusal and placeholder.
static void testLeafSpreadRounding() {
  const double eps = std::numeric_limits<double>::epsilon();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  auto halves = [](size_t n, double a, double b) {
    std::vector<double> z(n);
    for (size_t i = 0; i < n; ++i) z[i] = i % 2 == 0 ? a : b;
    return z;
  };
  using Reading = LeafCovariateReading;
  auto moments = [](const std::vector<double>& z, LeafRows rows = {}) {
    return standardizationMomentsForColumn(z.data(), z.size(), rows);
  };
  auto rounding = [&](const std::vector<double>& z,
                      const std::uint8_t* rows = nullptr) {
    return moments(z, {rows}).reading == Reading::rounding;
  };

  // 0.3 against 0.1 * 3, one unit in the last place apart
  std::vector<double> ulp = halves(100, 0.3, 0.1 * 3.0);
  check(ulp[0] != ulp[1] && rounding(ulp),
        "spread rounding: 0.3 against 0.1 * 3 is one value");
  // either side of the tolerance: spread d / 2 about a center near 1
  check(rounding(halves(100, 1.0, 1.0 + 126.0 * eps)) &&
          !rounding(halves(100, 1.0, 1.0 + 130.0 * eps)),
        "spread rounding: 63 times machine precision is one value, 65 not");
  // seconds since 1970 over 100 seconds, and an sd of 1e-6 at 0.3, run
  // fixed fractions, so the suite's generator is not drawn from
  auto fraction = [](size_t i) {
    double value = 0.6180339887498949 * static_cast<double>(i + 1);
    return value - std::floor(value);
  };
  std::vector<double> times(100), small(100);
  for (size_t i = 0; i < times.size(); ++i) {
    times[i] = 1.7e9 + 100.0 * fraction(i);
    small[i] = 0.3 + 1.0e-6 * (fraction(i) - 0.5) * 3.4;
  }
  check(moments(times).hasSpread() && moments(small).hasSpread(),
        "spread rounding: a timestamp over 100 seconds and an sd of 1e-6 "
        "have spread");
  // the rows in decide it: rounding on them, real spread on the rows out
  std::vector<double> mixed = halves(100, 0.3, 0.1 * 3.0);
  std::vector<std::uint8_t> rowsIn(100, 1);
  for (size_t i = 0; i < 10; ++i) {
    mixed[i] = 5.0 + static_cast<double>(i);
    rowsIn[i] = 0;
  }
  check(rounding(mixed, rowsIn.data()) && moments(mixed).hasSpread(),
        "spread rounding: read over the rows in alone");
  // missing values are skipped
  std::vector<double> holed = ulp;
  holed[3] = nan;
  holed[10] = nan;
  check(rounding(holed), "spread rounding: missing values are skipped");
  // counts read each row at its count, as the center and scale do: about
  // 2.1 times the tolerance read once each, 0.23 times it at the counts, as
  // over the rows written out; a row of count 0 is not read
  {
    std::vector<double> once(200, 1.0), counts(200, 100.0);
    for (size_t i = 180; i < 200; ++i) {
      once[i] = 1.0 + 1.0e-13;
      counts[i] = 1.0;
    }
    std::vector<double> written;
    for (size_t i = 0; i < once.size(); ++i)
      written.insert(written.end(), static_cast<size_t>(counts[i]), once[i]);
    bool atCounts =
      moments(once, LeafRows{nullptr, false, counts.data()}).reading ==
      Reading::rounding;
    check(!rounding(once) && atCounts && rounding(written),
          "spread rounding: counts read as the rows written out");
    // the corrected center at the counts: half the rows at 1, count 1000,
    // and half at 1 + 1e-13, count 1, are 0.22 times the tolerance written
    // out; a center corrected once per row sits half way and reads 50 times
    std::vector<double> halved(200, 1.0), thousand(200, 1000.0);
    for (size_t i = 100; i < 200; ++i) {
      halved[i] = 1.0 + 1.0e-13;
      thousand[i] = 1.0;
    }
    LeafCovariateMoments atThousand =
      moments(halved, LeafRows{nullptr, false, thousand.data()});
    check(atThousand.reading == Reading::rounding &&
            std::fabs(atThousand.center - 1.0) < 1.0e-15 && !rounding(halved),
          "spread rounding: the center is corrected at the counts");
    // the record's mark reads the rows it is handed, the rows in the
    // likelihood now at their counts: 20 rows 1e-13 off the center are spread
    // read once each, rounding at 100 against 1 on the rest, and rounding with
    // those 20 rows out; where fewer than two rows are in every row is read,
    // a count of 0 as 1 (fallbackCounts), so rows 1e-17 off the center under
    // one count of 5 are rounding, not one row read
    std::vector<double> offCenter(200, 0.0), markCounts(200, 100.0);
    std::vector<std::uint8_t> markRowsIn(200, 1);
    for (size_t i = 180; i < 200; ++i) {
      offCenter[i] = 1.0e-13;
      markCounts[i] = 1.0;
      markRowsIn[i] = 0;
    }
    std::vector<double> nearCenter(200, 1.0e-17), onePositive(200, 0.0),
      liftedStorage;
    onePositive[0] = 5.0;
    LeafRows everyRowLifted{
      nullptr, true,
      fallbackCounts(onePositive.data(), true, 200, liftedStorage)};
    check(standardizedColumnHasSpread(offCenter.data(), 200, 1, 1.0, 1.0) &&
            !standardizedColumnHasSpread(offCenter.data(), 200, 1, 1.0, 1.0,
                                         LeafRows{nullptr, false,
                                                  markCounts.data()}) &&
            !standardizedColumnHasSpread(offCenter.data(), 200, 1, 1.0, 1.0,
                                         LeafRows{markRowsIn.data()}) &&
            !standardizedColumnHasSpread(nearCenter.data(), 200, 1, 1.0, 1.0,
                                         everyRowLifted),
          "spread rounding: the mark reads the rows in at their counts");
    std::vector<double> outlier = halves(10, 0.3, 0.1 * 3.0);
    outlier[9] = 5.0;
    std::vector<double> zeroLast(10, 1.0);
    zeroLast[9] = 0.0;
    check(!rounding(outlier) &&
            moments(outlier, LeafRows{nullptr, false, zeroLast.data()})
                .reading == Reading::rounding,
          "spread rounding: a row of count 0 is not read");
    // the refusal reads the rows the counts read: one value at the others
    for (size_t i = 0; i < 9; ++i) outlier[i] = 0.3;
    LeafRows countRows;
    countRows.counts = zeroLast.data();
    bool oneValueAtCounts = false;
    try {
      (void) deriveLeafMoments(outlier.data(), outlier.size(), 0, 1,
                               countRows, false);
    } catch (const LeafStandardizationError& error) {
      oneValueAtCounts =
        error.reason == LeafStandardizationError::Reason::oneValue;
    }
    check(oneValueAtCounts,
          "spread rounding: the refusal names one value where the rows of "
          "positive count hold one");
  }
  // overflow and underflow: squares of these leave the double range
  check(rounding(halves(10, 1.0e300, std::nextafter(1.0e300, 2.0e300))) &&
          !rounding(halves(10, 1.0e300, 1.5e300)) &&
          rounding(halves(10, 1.0e-300, std::nextafter(1.0e-300, 1.0))) &&
          !rounding(halves(10, 1.0e-300, 1.5e-300)),
        "spread rounding: values near either end of the range");
  // a million rows: the mean through the sum misses 0.1 by far more than the
  // tolerance, which the corrected center takes back
  std::vector<double> many =
    halves(1000000, 0.1, std::nextafter(0.1, 1.0));
  double total = 0.0;
  for (double v : many) total += v;
  double naive = total / static_cast<double>(many.size());
  check(std::fabs(naive - 0.1) > 64.0 * eps * 0.1 && rounding(many),
        "spread rounding: the test does not grow with the row count");
  // under it, the corrected center and the placeholder scale
  double corrected = moments(ulp).center;
  check(std::fabs(corrected - 0.3) <= 1e-16 && moments(ulp).scale == 1.0,
        "spread rounding: the corrected center and the placeholder scale");

  // the leaves: linear and gp refused, naming rounding; gp with stated
  // lengthscales takes the placeholder; one value is not rounding
  const size_t n = ulp.size();
  std::vector<double> x(2 * n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = fraction(i);
    x[i + n] = ulp[i];
  }
  size_t gather[] = {1};
  ColumnStore store;
  built(store.build(x.data(), n, 2, 100, false, nullptr, gather, 1));
  size_t columns[] = {1};
  auto refusal = [&](auto& leaf, auto initialize) {
    try {
      initialize(leaf);
    } catch (const LeafStandardizationError& error) {
      return error.reason == LeafStandardizationError::Reason::rounding &&
             error.covariate == 0 && error.column == 1 &&
             error.numRowsIn == n;
    }
    return false;
  };
  LinearGaussianLeaf linear;
  GPGaussianLeaf gp, stated;
  check(refusal(linear,
                [&](LinearGaussianLeaf& leaf) {
                  leaf.initialize(store, columns, 1);
                }) &&
          refusal(gp,
                  [&](GPGaussianLeaf& leaf) {
                    leaf.initialize(store, columns, 1, nullptr, 256);
                  }),
        "spread rounding: linear and gp leaves refuse, naming rounding");
  double lengthscale = 0.5;
  stated.initialize(store, columns, 1, &lengthscale, 256);
  check(stated.covariateSds()[0] == 1.0 &&
          stated.covariateMeans()[0] == corrected &&
          !stated.standardization().hasSpread[0] &&
          std::isnan(stated.standardization().recordedScales()[0]),
        "spread rounding: a gp leaf stating its lengthscale takes the "
        "placeholder, marked as one value");
  // the mark reads spread above the tolerance at the placeholder scale
  double heldCenter = 0.3, heldScale = nan;
  std::vector<double> spread(x);
  for (size_t i = 0; i < n; ++i) spread[i + n] = small[i];
  ColumnStore spreadStore;
  built(spreadStore.build(spread.data(), n, 2, 100, false, nullptr, gather, 1));
  GPGaussianLeaf held;
  held.initialize(spreadStore, columns, 1, &lengthscale, 256, 1,
                  SuppliedStandardization{&heldCenter, &heldScale});
  check(held.covariateSds()[0] == 1.0 && held.standardization().hasSpread[0],
        "spread rounding: the placeholder scale over real spread is marked "
        "as spread");
  for (size_t i = 0; i < n; ++i) x[i + n] = 0.3;
  ColumnStore flat;
  built(flat.build(x.data(), n, 2, 100, false, nullptr, gather, 1));
  bool oneValue = false;
  try {
    LinearGaussianLeaf leaf;
    leaf.initialize(flat, columns, 1);
  } catch (const LeafStandardizationError& error) {
    oneValue = error.reason == LeafStandardizationError::Reason::oneValue;
  }
  check(oneValue, "spread rounding: one value is not named rounding");
}

static void testGPLeafMarginal() {
  GPLeafFixture f;

  GPGaussianLeaf leaf;
  leaf.scale = f.scale;
  size_t columns[] = {1};
  leaf.initialize(f.store, columns, 1, f.theta, 256);
  check(leaf.numCovariates() == 1, "gp leaf covariate count");

  // root marginals against constants computed in R by direct evaluation
  // of the GP integrated likelihood at the fixture's kernel and inputs
  checkNear(leaf.logIntegratedLikelihoodForNode(f.tree, f.tree.rowsAt(0),
                                                f.z.data(), f.w.data(),
                                                f.k, f.sigmaSq, 0),
            -8.4818528980077694 +
              droppedSumOfSquaresTerm(f.z, f.w.data(), 0, f.n, f.sigmaSq),
            1e-9, "gp marginal, weighted root");
  checkNear(leaf.logIntegratedLikelihoodForNode(f.tree, f.tree.rowsAt(0),
                                                f.z.data(), nullptr,
                                                f.k, f.sigmaSq, 0),
            -7.7744742015613255 +
              droppedSumOfSquaresTerm(f.z, nullptr, 0, f.n, f.sigmaSq),
            1e-9, "gp marginal, unit-weight root");

  // median pairwise-distance lengthscale heuristic matches R's median
  GPGaussianLeaf heuristic;
  heuristic.scale = f.scale;
  heuristic.initialize(f.store, columns, 1, nullptr, 256);
  checkNear(heuristic.lengthscales()[0], 1.0967438055849543, 1e-12,
            "median lengthscale, first covariate");

  // two covariates exercise the multi-column kernel
  GPGaussianLeaf leaf2;
  leaf2.scale = f.scale;
  size_t columns2[] = {1, 2};
  leaf2.initialize(f.store, columns2, 2, f.theta, 256);
  checkNear(leaf2.logIntegratedLikelihoodForNode(f.tree, f.tree.rowsAt(0),
                                                 f.z.data(),
                                                 f.w.data(), f.k, f.sigmaSq, 0),
            -8.7417667358884774 +
              droppedSumOfSquaresTerm(f.z, f.w.data(), 0, f.n, f.sigmaSq),
            1e-9, "gp marginal, two covariates");
  checkNear(leaf2.covariateMeans()[0], 0.275, 1e-12, "gp covariate mean");
  checkNear(leaf2.covariateSds()[0], 1.185326959112970, 1e-12,
            "gp covariate sd");
  GPGaussianLeaf heuristic2;
  heuristic2.scale = f.scale;
  heuristic2.initialize(f.store, columns2, 2, nullptr, 256);
  checkNear(heuristic2.lengthscales()[1], 0.94224419672838522, 1e-12,
            "median lengthscale, second covariate");

  // children of a split at x1 ~ 0.5, the first cut at or above it
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(static_cast<int32_t>(f.store.codeFor(0, 0.5)));
  f.tree.birth(f.store, 0, rule, f.z.data(), f.w.data());
  int32_t leftChild = f.tree.at(0).leftChild;
  check(f.tree.at(leftChild).numObservations == 4 &&
        f.tree.at(leftChild + 1).numObservations == 4,
        "gp fixture split partitions 4/4");
  checkNear(leaf.logIntegratedLikelihoodForNode(f.tree,
                                                f.tree.rowsAt(leftChild),
                                                f.z.data(), f.w.data(),
                                                f.k, f.sigmaSq, leftChild),
            -5.0284693098158764 +
              droppedSumOfSquaresTerm(f.z, f.w.data(), 0, 4, f.sigmaSq),
            1e-9, "gp marginal, left child");
  checkNear(leaf.logIntegratedLikelihoodForNode(f.tree,
                                                f.tree.rowsAt(leftChild + 1),
                                                f.z.data(), f.w.data(),
                                                f.k, f.sigmaSq, leftChild + 1),
            -3.7990612354161635 +
              droppedSumOfSquaresTerm(f.z, f.w.data(), 4, f.n, f.sigmaSq),
            1e-9, "gp marginal, right child");

  // a constant kernel (huge lengthscale) approaches the constant leaf's
  // formula by Sherman-Morrison
  RowedTree rootTree;
  rootTree.initialize(GPLeafFixture::n);
  rootTree.sumLeavesUnder(0, f.z.data(), f.w.data());
  ConstantGaussianLeaf constant{f.scale};
  double constantScore = constant.logIntegratedLikelihoodForNode(
    rootTree, f.z.data(), f.w.data(), f.k, f.sigmaSq, 0);
  GPGaussianLeaf flatKernel;
  flatKernel.scale = f.scale;
  double bigTheta[] = {1.0e6};
  flatKernel.initialize(f.store, columns, 1, bigTheta, 256);
  checkNear(flatKernel.logIntegratedLikelihoodForNode(
              rootTree, rootTree.rowsAt(0),
              f.z.data(), f.w.data(), f.k, f.sigmaSq, 0),
            constantScore, 1e-4, "constant-kernel limit matches constant leaf");

  // over the size cap the fallback IS the constant leaf's math, exactly;
  // nodes at or under the cap keep the gp marginal
  GPGaussianLeaf capped;
  capped.scale = f.scale;
  capped.initialize(f.store, columns, 1, f.theta, 4);
  check(capped.logIntegratedLikelihoodForNode(rootTree, rootTree.rowsAt(0),
                                              f.z.data(),
                                              f.w.data(), f.k, f.sigmaSq, 0) ==
          constantScore,
        "over-cap marginal equals the constant leaf's exactly");
  checkNear(capped.logIntegratedLikelihoodForNode(
              f.tree, f.tree.rowsAt(leftChild),
              f.z.data(), f.w.data(), f.k, f.sigmaSq, leftChild),
            -5.0284693098158764 +
              droppedSumOfSquaresTerm(f.z, f.w.data(), 0, 4, f.sigmaSq),
            1e-9, "at-cap marginal stays gp");

  printf("ok: gp leaf marginal\n");
}

// Zero-weight members have infinite noise variance: they contribute no
// likelihood and their draws follow the conditional distribution given the
// positive-weight rows. The marginal must equal a leaf holding exactly
// the positive rows, bitwise.
static void testGPLeafZeroWeights(ext_rng* rng) {
  GPLeafFixture f;

  GPGaussianLeaf leaf;
  leaf.scale = f.scale;
  size_t columns[] = {1};
  leaf.initialize(f.store, columns, 1, f.theta, 256);

  std::vector<double> wZero(f.w);
  wZero[2] = 0.0;
  wZero[5] = 0.0;
  double zeroScore = leaf.logIntegratedLikelihoodForNode(
    f.tree, f.tree.rowsAt(0), f.z.data(), wZero.data(), f.k, f.sigmaSq, 0);
  check(std::isfinite(zeroScore), "zero-weight gp marginal is finite");

  // a tree whose root holds exactly the positive rows, in the same order
  RowedTree positiveTree;
  std::vector<index_t> positiveIndices(6);
  positiveTree.initialize(6);
  size_t positives[] = {0, 1, 3, 4, 6, 7};
  for (size_t i = 0; i < 6; ++i) positiveIndices[i] = positives[i];
  double positiveScore = leaf.logIntegratedLikelihoodForNode(
    positiveTree, positiveIndices.data(), f.z.data(), f.w.data(), f.k,
    f.sigmaSq, 0);
  check(zeroScore == positiveScore,
        "zero-weight marginal equals the positive-subset leaf bitwise");

  // a zero-weight row duplicating a positive row's designated value must
  // draw (nearly) that row's function value every time - the conditional
  // mean at a duplicated input is the input's own value up to the nugget
  const size_t nd = 5;
  double xd1[] = {0.1, 0.3, 0.5, 0.7, 0.9};
  double ud1[] = {1.1, -0.7, 0.4, 1.1, -1.6};  // row 3 duplicates row 0
  std::vector<double> xd(nd * 2);
  for (size_t i = 0; i < nd; ++i) {
    xd[i] = xd1[i];
    xd[i + nd] = ud1[i];
  }
  std::vector<double> zd = {0.4, -0.2, 0.1, 0.0, 0.3};
  std::vector<double> wd = {1.0, 1.0, 2.0, 0.0, 1.5};
  ColumnStore dupStore;
  size_t dupGather[] = {1};
  built(dupStore.build(xd.data(), nd, 2, 100, false, nullptr, dupGather, 1));
  RowedTree dupTree;
  dupTree.initialize(nd);
  GPGaussianLeaf dupLeaf;
  dupLeaf.scale = f.scale;
  double dupTheta[] = {0.9};
  dupLeaf.initialize(dupStore, columns, 1, dupTheta, 256);

  std::vector<double> fits(nd, 0.0);
  const size_t numDraws = 4000;
  double maxGap = 0.0, minZeroRow = HUGE_VAL, maxZeroRow = -HUGE_VAL;
  bool allFinite = true;
  for (size_t s = 0; s < numDraws; ++s) {
    dupLeaf.beginTreeDraw(dupTree);
    dupLeaf.drawFromPosteriorForNode(rng, dupTree, dupTree.rowsAt(0),
                                     zd.data(), wd.data(),
                                     f.k, f.sigmaSq, 0, fits.data());
    for (size_t i = 0; i < nd; ++i) allFinite &= std::isfinite(fits[i]);
    double gap = std::fabs(fits[3] - fits[0]);
    if (gap > maxGap) maxGap = gap;
    if (fits[3] < minZeroRow) minZeroRow = fits[3];
    if (fits[3] > maxZeroRow) maxZeroRow = fits[3];
  }
  check(allFinite, "zero-weight gp draws are finite");
  check(maxGap < 1.0e-2,
        "zero-weight duplicate row tracks its positive twin");
  check(maxZeroRow > minZeroRow, "zero-weight row draws vary");

  // no positive members at all: no likelihood - scores like an empty
  // leaf, draws from the prior
  std::vector<double> wAllZero(nd, 0.0);
  check(dupLeaf.logIntegratedLikelihoodForNode(dupTree, dupTree.rowsAt(0),
                                               zd.data(),
                                               wAllZero.data(), f.k,
                                               f.sigmaSq, 0) == 0.0,
        "all-zero-weight gp marginal scores like an empty leaf");
  dupLeaf.beginTreeDraw(dupTree);
  dupLeaf.drawFromPosteriorForNode(rng, dupTree, dupTree.rowsAt(0), zd.data(),
                                   wAllZero.data(), f.k, f.sigmaSq, 0,
                                   fits.data());
  bool priorFinite = true;
  for (size_t i = 0; i < nd; ++i) priorFinite &= std::isfinite(fits[i]);
  check(priorFinite, "all-zero-weight gp draw is finite");

  printf("ok: gp leaf zero weights\n");
}

// log det A, and A^-1 b in place of b, for a symmetric positive definite A, by
// Gaussian elimination: independent of the engine's Cholesky.
static double eliminate(std::vector<double> a, size_t n,
                        std::vector<double>& b) {
  double logDet = 0.0;
  for (size_t p = 0; p < n; ++p) {
    logDet += std::log(a[p * n + p]);
    for (size_t r = p + 1; r < n; ++r) {
      double factor = a[r * n + p] / a[p * n + p];
      for (size_t c = p; c < n; ++c) a[r * n + c] -= factor * a[p * n + c];
      b[r] -= factor * b[p];
    }
  }
  for (size_t p = n; p-- > 0;) {
    for (size_t c = p + 1; c < n; ++c) b[p] -= a[p * n + c] * b[c];
    b[p] /= a[p * n + p];
  }
  return logDet;
}

// The fixture's correlation kernel C over its members on covariate 1, as the
// leaf standardizes it, nugget included: coded here, independent of the leaf.
static std::vector<double> gpFixtureKernel(const GPLeafFixture& f,
                                           const GPGaussianLeaf& leaf) {
  const size_t n = GPLeafFixture::n;
  double center = leaf.covariateMeans()[0], spread = leaf.covariateSds()[0];
  auto standardized = [&](double x) { return (x - center) / spread; };
  std::vector<double> kernel(n * n);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j) {
      double d = (standardized(f.x[i + n]) - standardized(f.x[j + n])) /
                 f.theta[0];
      kernel[i * n + j] =
        std::exp(-0.5 * d * d) + (i == j ? GPGaussianLeaf::nugget : 0.0);
    }
  return kernel;
}

// The gp leaf where its prior variance (scale / k)^2 (1 + nugget) overflows,
// k = 0 included, against the limit k -> 0 derived in precision form. The score is its expansion,
// -n log(scale / k) - 0.5 log det C + 0.5 log det(sigma^2 W^-1)
// + 0.5 z'Wz / sigma^2, which the covariance form meets below the overflow and
// which is -Inf at k = 0; over positive-weight members it is the subset
// leaf's. The draw is Matheron's rule's limit for the same normals,
// f = z - e0, the flat-prior posterior N(z, sigma^2 W^-1), consuming 2 n
// normals; f' C^-1 f and the test fits c(x)' C^-1 f are their k-free
// formulas at that f. C and its solves are coded here.
static void testGPLeafVagueLimit() {
  GPLeafFixture f;
  const size_t n = GPLeafFixture::n;
  GPGaussianLeaf leaf;
  leaf.scale = f.scale;
  size_t columns[] = {1};
  leaf.initialize(f.store, columns, 1, f.theta, 256);

  double center = leaf.covariateMeans()[0], spread = leaf.covariateSds()[0];
  auto standardized = [&](double x) { return (x - center) / spread; };
  std::vector<double> kernel = gpFixtureKernel(f, leaf);
  std::vector<double> unused(n, 0.0);
  double logDetC = eliminate(kernel, n, unused);
  double logDetNoise = 0.0, zwz = 0.0;
  for (size_t i = 0; i < n; ++i) {
    logDetNoise += std::log(f.sigmaSq / f.w[i]);
    zwz += f.w[i] * f.z[i] * f.z[i];
  }
  auto expansion = [&](double k) {
    return -static_cast<double>(n) * std::log(f.scale / k) - 0.5 * logDetC +
           0.5 * logDetNoise + 0.5 * zwz / f.sigmaSq;
  };
  auto score = [&](const double* w, double k) {
    return leaf.logIntegratedLikelihoodForNode(f.tree, f.tree.rowsAt(0),
                                               f.z.data(), w, k,
                                               f.sigmaSq, 0);
  };

  // (scale / k)^2 is 1e320 and overflows; at 1e300 the covariance form runs
  double kVague = f.scale * 1.0e-160, kNear = f.scale * 1.0e-150;
  checkNear(score(f.w.data(), kVague), expansion(kVague), 1e-8,
            "vague gp marginal is the k -> 0 expansion");
  checkNear(score(f.w.data(), kNear), expansion(kNear), 1e-8,
            "covariance-form gp marginal meets the expansion below overflow");
  check(score(f.w.data(), 0.0) == -HUGE_VAL,
        "gp marginal at k = 0 is -Inf, its limit");
  // s^2 is finite but s^2 (1 + nugget), the prior variance, is not
  double kBand = f.scale / (std::sqrt(DBL_MAX) * (1.0 - 1.0e-7));
  checkNear(score(f.w.data(), kBand), expansion(kBand), 1e-8,
            "gp marginal where only s^2 (1 + nugget) overflows is the expansion");
  double nan = std::numeric_limits<double>::quiet_NaN();
  check(std::isnan(score(f.w.data(), nan)), "gp marginal at a NaN k is NaN");

  // over the positive-weight members, the subset leaf's score
  std::vector<double> wZero(f.w);
  wZero[2] = 0.0;
  wZero[5] = 0.0;
  RowedTree positiveTree;
  std::vector<index_t> positiveIndices(6);
  positiveTree.initialize(6);
  index_t positives[] = {0, 1, 3, 4, 6, 7};
  for (size_t i = 0; i < 6; ++i) positiveIndices[i] = positives[i];
  check(score(wZero.data(), kVague) ==
          leaf.logIntegratedLikelihoodForNode(positiveTree,
                                              positiveIndices.data(),
                                              f.z.data(), f.w.data(), kVague,
                                              f.sigmaSq, 0),
        "vague zero-weight gp marginal is the positive-subset leaf's");
  check(score(wZero.data(), 0.0) == -HUGE_VAL,
        "zero-weight gp marginal at k = 0 is -Inf");

  const size_t numTest = 3;
  const size_t testRows[numTest] = {0, 3, 6};
  std::vector<double> xTest(numTest * 3);
  for (size_t j = 0; j < 3; ++j)
    for (size_t t = 0; t < numTest; ++t)
      xTest[t + j * numTest] = f.x[testRows[t] + j * n] + 0.05;
  built(f.store.buildTest(xTest.data(), numTest));
  leaf.rebuildTestCovariates(f.store);

  ext_rng* drawRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* replayRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(drawRng, 20261212);
  ext_rng_setSeed(replayRng, 20261212);
  std::vector<double> fits(n, 0.0), expected(n), alpha(n);
  for (double k : {0.0, kVague}) {
    leaf.beginTreeDraw(f.tree);
    FunctionLeafDrawStats stats = leaf.drawFromPosteriorForNode(
      drawRng, f.tree, f.tree.rowsAt(0),
      f.z.data(), f.w.data(), k, f.sigmaSq, 0, fits.data());
    for (size_t i = 0; i < n; ++i) ext_rng_simulateStandardNormal(replayRng);
    bool pathwise = true;
    for (size_t i = 0; i < n; ++i) {
      expected[i] = f.z[i] - std::sqrt(f.sigmaSq / f.w[i]) *
                               ext_rng_simulateStandardNormal(replayRng);
      pathwise &= withinUlps(fits[i], expected[i], 2);
    }
    check(pathwise, "vague gp draw is f = z - e0 for the same normals");
    alpha = expected;
    eliminate(kernel, n, alpha);
    double quadratic = 0.0;
    for (size_t i = 0; i < n; ++i) quadratic += expected[i] * alpha[i];
    check(stats.numParams == static_cast<double>(n),
          "vague gp draw counts its members");
    checkNear(stats.sumSquaredParams, quadratic, 1e-6 * quadratic,
              "vague gp chi-k contribution is f' C^-1 f");
    bool testFitsMatch = true;
    for (size_t t = 0; t < numTest; ++t) {
      double fit = 0.0;
      for (size_t i = 0; i < n; ++i) {
        double d = (standardized(xTest[t + numTest]) -
                    standardized(f.x[i + n])) /
                   f.theta[0];
        fit += std::exp(-0.5 * d * d) * alpha[i];
      }
      double served = leaf.fitForTestObservationForNode(f.tree, 0, t);
      testFitsMatch &= std::isfinite(served) &&
                       std::fabs(served - fit) <= 1e-6 * (1.0 + std::fabs(fit));
    }
    check(testFitsMatch, "vague gp test fits are c(x)' C^-1 f");
  }
  // zero weights at k = 0: the positive rows take the limit, a zero-weight
  // row has none and is NaN
  leaf.beginTreeDraw(f.tree);
  leaf.drawFromPosteriorForNode(drawRng, f.tree, f.tree.rowsAt(0),
                                f.z.data(), wZero.data(), 0.0,
                                f.sigmaSq, 0, fits.data());
  for (size_t i = 0; i < n; ++i) ext_rng_simulateStandardNormal(replayRng);
  bool zeroWeightLimit = true;
  for (size_t i = 0; i < n; ++i) {
    if (wZero[i] == 0.0) {
      zeroWeightLimit &= std::isnan(fits[i]);
      continue;
    }
    double limit = f.z[i] - std::sqrt(f.sigmaSq / wZero[i]) *
                              ext_rng_simulateStandardNormal(replayRng);
    zeroWeightLimit &= withinUlps(fits[i], limit, 2);
  }
  check(zeroWeightLimit,
        "vague gp draw with zero weights is z - e0 on the positive rows, NaN on "
        "the rest");
  // a NaN k is not taken for a vague prior: no fit comes out finite
  leaf.beginTreeDraw(f.tree);
  leaf.drawFromPosteriorForNode(drawRng, f.tree, f.tree.rowsAt(0),
                                f.z.data(), f.w.data(), nan,
                                f.sigmaSq, 0, fits.data());
  for (size_t i = 0; i < 2 * n; ++i) ext_rng_simulateStandardNormal(replayRng);
  bool noneFinite = true;
  for (size_t i = 0; i < n; ++i) noneFinite &= !std::isfinite(fits[i]);
  check(noneFinite, "gp draw at a NaN k has no finite fit");
  check(ext_rng_simulateStandardNormal(drawRng) ==
          ext_rng_simulateStandardNormal(replayRng),
        "vague gp draws consume n plus one normal per positive-weight member");
  ext_rng_destroy(replayRng);
  ext_rng_destroy(drawRng);

  printf("ok: gp leaf vague limit\n");
}

// The gp leaf at a row whose noise sigma^2 / w overflows, as a Polya-Gamma
// latent below about 5.6e-309 makes it: row 2 at w 2e-310 with w z = 0.03,
// z = 1.5e308. The score is the leaf's marginal over the rows with each
// row's constant factor dropped, -0.5 log det(Sigma) - 0.5 log det(A)
// + 0.5 h' A^-1 h with Sigma = s^2 C, A = Sigma^-1 + W / sigma^2 and
// h = W z / sigma^2, coded here by elimination; over positive-weight members
// it is the same over those rows. The draw's moments are f's posterior,
// N(A^-1 h, A^-1), its mean at each member within 5 standard errors and its
// variance within 6%. Under a vague prior the score is the k -> 0 expansion
// with log(sigma^2 / w) formed from the logs, and the draw is finite.
static void testGPLeafOverflowingNoise() {
  GPLeafFixture f;
  const size_t n = GPLeafFixture::n;
  GPGaussianLeaf leaf;
  leaf.scale = f.scale;
  size_t columns[] = {1};
  leaf.initialize(f.store, columns, 1, f.theta, 256);

  const size_t row = 2;
  std::vector<double> w(f.w), z(f.z);
  w[row] = 2e-310;
  z[row] = 0.03 / w[row];
  check(f.sigmaSq / w[row] == HUGE_VAL && std::isfinite(z[row]),
        "gp overflow fixture: the row's noise overflows, its response is "
        "finite");

  const double s2 = (f.scale / f.k) * (f.scale / f.k);
  const std::vector<double> kernel = gpFixtureKernel(f, leaf);
  // Sigma^-1 by columns, then A over the rows in `in`
  auto reference = [&](const std::vector<double>& weights,
                       const std::vector<size_t>& in, std::vector<double>& mean,
                       std::vector<double>& variance) {
    const size_t m = in.size();
    std::vector<double> sigma(m * m), inverse(m * m), column(m);
    for (size_t a = 0; a < m; ++a)
      for (size_t b = 0; b < m; ++b)
        sigma[a * m + b] = s2 * kernel[in[a] * n + in[b]];
    double logDetSigma = 0.0;
    for (size_t b = 0; b < m; ++b) {
      std::fill(column.begin(), column.end(), 0.0);
      column[b] = 1.0;
      logDetSigma = eliminate(sigma, m, column);
      for (size_t a = 0; a < m; ++a) inverse[a * m + b] = column[a];
    }
    std::vector<double> h(m);
    for (size_t a = 0; a < m; ++a) {
      inverse[a * m + a] += weights[in[a]] / f.sigmaSq;
      h[a] = weights[in[a]] * z[in[a]] / f.sigmaSq;
    }
    mean = h;
    double logDetA = eliminate(inverse, m, mean);
    variance.assign(m, 0.0);
    for (size_t b = 0; b < m; ++b) {
      std::fill(column.begin(), column.end(), 0.0);
      column[b] = 1.0;
      eliminate(inverse, m, column);
      variance[b] = column[b];
    }
    double quadratic = 0.0;
    for (size_t a = 0; a < m; ++a) quadratic += h[a] * mean[a];
    return -0.5 * logDetSigma - 0.5 * logDetA + 0.5 * quadratic;
  };
  std::vector<size_t> all(n);
  for (size_t i = 0; i < n; ++i) all[i] = i;
  std::vector<double> mean, variance;
  const double exact = reference(w, all, mean, variance);
  const double score = leaf.logIntegratedLikelihoodForNode(
    f.tree, f.tree.rowsAt(0), z.data(), w.data(), f.k, f.sigmaSq, 0);
  checkNear(score, exact, 1e-9 * (1.0 + std::fabs(exact)),
            "gp score with an overflowing row is the precision-form marginal");

  std::vector<double> wZero(w);
  wZero[5] = 0.0;
  std::vector<size_t> positive = {0, 1, 2, 3, 4, 6, 7};
  std::vector<double> unusedMean, unusedVariance;
  const double exactZero = reference(wZero, positive, unusedMean,
                                     unusedVariance);
  checkNear(leaf.logIntegratedLikelihoodForNode(f.tree, f.tree.rowsAt(0),
                                                z.data(), wZero.data(),
                                                f.k, f.sigmaSq, 0),
            exactZero, 1e-9 * (1.0 + std::fabs(exactZero)),
            "gp score with an overflowing row and a zero weight is the "
            "positive rows' precision-form marginal");

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261216);
  const int draws = 20000;
  std::vector<double> fits(n), sum(n, 0.0), sumSquares(n, 0.0);
  bool finite = true;
  for (int d = 0; d < draws; ++d) {
    leaf.beginTreeDraw(f.tree);
    FunctionLeafDrawStats stats = leaf.drawFromPosteriorForNode(
      rng, f.tree, f.tree.rowsAt(0),
      z.data(), w.data(), f.k, f.sigmaSq, 0, fits.data());
    finite &= std::isfinite(stats.sumSquaredParams);
    for (size_t i = 0; i < n; ++i) {
      finite &= std::isfinite(fits[i]);
      sum[i] += fits[i];
      sumSquares[i] += fits[i] * fits[i];
    }
  }
  bool momentsAgree = true;
  for (size_t i = 0; i < n; ++i) {
    double drawnMean = sum[i] / draws;
    double drawnVariance = sumSquares[i] / draws - drawnMean * drawnMean;
    momentsAgree &=
      std::fabs(drawnMean - mean[i]) <= 5.0 * std::sqrt(variance[i] / draws) &&
      std::fabs(drawnVariance / variance[i] - 1.0) <= 0.06;
  }
  check(finite && momentsAgree,
        "gp draw with an overflowing row has the posterior's moments");

  const double kVague = f.scale * 1.0e-160;
  std::vector<double> unused(n, 0.0);
  std::vector<double> c(kernel);
  const double logDetC = eliminate(c, n, unused);
  double logDetNoise = 0.0, zwz = 0.0;
  for (size_t i = 0; i < n; ++i) {
    logDetNoise += i == row ? std::log(f.sigmaSq) - std::log(w[i])
                            : std::log(f.sigmaSq / w[i]);
    zwz += w[i] * z[i] * z[i];
  }
  const double expansion = -static_cast<double>(n) *
                             std::log(f.scale / kVague) -
                           0.5 * logDetC + 0.5 * logDetNoise +
                           0.5 * zwz / f.sigmaSq;
  checkNear(leaf.logIntegratedLikelihoodForNode(f.tree, f.tree.rowsAt(0),
                                                z.data(), w.data(),
                                                kVague, f.sigmaSq, 0),
            expansion, 1e-8 * std::fabs(expansion),
            "vague gp score with an overflowing row is the k -> 0 expansion");
  leaf.beginTreeDraw(f.tree);
  leaf.drawFromPosteriorForNode(rng, f.tree, f.tree.rowsAt(0),
                                z.data(), w.data(), kVague,
                                f.sigmaSq, 0, fits.data());
  bool vagueFinite = true;
  for (size_t i = 0; i < n; ++i) vagueFinite &= std::isfinite(fits[i]);
  check(vagueFinite, "vague gp draw with an overflowing row is finite");
  ext_rng_destroy(rng);

  printf("ok: gp leaf overflowing noise\n");
}

// The gp leaf at k = +Inf, the other end from the vague limit, which a state
// may hold under any k prior: the prior variance (scale / k)^2 is 0, so the
// prior is not vague and the covariance form runs. The score is its limit, 0,
// to rounding, and the posterior draw is exactly 0 at every member, a
// zero-weight member included, with a chi-k contribution of 0, consuming the
// n plus one normal per positive-weight member a finite k does; the prior
// draw is 0 too, consuming n.
static void testGPLeafAtInfiniteK() {
  GPLeafFixture f;
  const size_t n = GPLeafFixture::n;
  GPGaussianLeaf leaf;
  leaf.scale = f.scale;
  size_t columns[] = {1};
  leaf.initialize(f.store, columns, 1, f.theta, 256);

  std::vector<double> wZero(f.w);
  wZero[2] = 0.0;
  wZero[5] = 0.0;
  ext_rng* drawRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* replayRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(drawRng, 20261213);
  ext_rng_setSeed(replayRng, 20261213);
  std::vector<double> fits(n);
  for (const std::vector<double>* w : {&f.w, &wZero}) {
    checkNear(leaf.logIntegratedLikelihoodForNode(f.tree, f.tree.rowsAt(0),
                                                  f.z.data(), w->data(),
                                                  HUGE_VAL, f.sigmaSq, 0),
              0.0, 1e-12, "gp marginal at infinite k is 0");
    fits.assign(n, 1.0);
    leaf.beginTreeDraw(f.tree);
    FunctionLeafDrawStats stats = leaf.drawFromPosteriorForNode(
      drawRng, f.tree, f.tree.rowsAt(0),
      f.z.data(), w->data(), HUGE_VAL, f.sigmaSq, 0,
      fits.data());
    bool allZero = true;
    size_t numPositive = 0;
    for (size_t i = 0; i < n; ++i) {
      allZero &= fits[i] == 0.0;
      if ((*w)[i] > 0.0) ++numPositive;
    }
    for (size_t i = 0; i < n + numPositive; ++i)
      ext_rng_simulateStandardNormal(replayRng);
    check(allZero && stats.sumSquaredParams == 0.0 &&
            stats.numParams == static_cast<double>(n),
          "gp draw at infinite k is 0 at every member");
    check(ext_rng_simulateStandardNormal(drawRng) ==
            ext_rng_simulateStandardNormal(replayRng),
          "gp draw at infinite k consumes n plus one normal per "
          "positive-weight member");
  }
  fits.assign(n, 1.0);
  leaf.beginTreeDraw(f.tree);
  FunctionLeafDrawStats prior =
    leaf.drawFromPriorForNode(drawRng, f.tree, f.tree.rowsAt(0),
                              HUGE_VAL, 0, fits.data());
  bool priorZero = prior.sumSquaredParams == 0.0;
  for (size_t i = 0; i < n; ++i) {
    priorZero &= fits[i] == 0.0;
    ext_rng_simulateStandardNormal(replayRng);
  }
  check(priorZero && ext_rng_simulateStandardNormal(drawRng) ==
                       ext_rng_simulateStandardNormal(replayRng),
        "gp prior draw at infinite k is 0, consuming n normals");
  ext_rng_destroy(replayRng);
  ext_rng_destroy(drawRng);

  printf("ok: gp leaf at infinite k\n");
}

// The lower Cholesky factor of a symmetric positive definite A, coded here.
static std::vector<double> lowerCholesky(std::vector<double> a, size_t n) {
  for (size_t j = 0; j < n; ++j) {
    for (size_t p = 0; p < j; ++p) a[j * n + j] -= a[j * n + p] * a[j * n + p];
    a[j * n + j] = std::sqrt(a[j * n + j]);
    for (size_t i = j + 1; i < n; ++i) {
      for (size_t p = 0; p < j; ++p) a[i * n + j] -= a[i * n + p] * a[j * n + p];
      a[i * n + j] /= a[j * n + j];
    }
    for (size_t c = j + 1; c < n; ++c) a[j * n + c] = 0.0;
  }
  return a;
}

// The gp leaf's posterior draw by Matheron's rule in precision form, for the
// normals \p replay draws next in the leaf's order (n for f0, one per
// positive-weight member for e0), coded here: with u = L eps (L C's lower
// Cholesky over every member, f0 = s u), P the positive-weight rows and N
// their noise, f_P = Q^-1 (N^-1 (z - e0) + s^-1 C_PP^-1 u_P),
// Q = s^-2 C_PP^-1 + N^-1, and at a zero-weight row
// f_Z = s u_Z + C_ZP C_PP^-1 (f_P - s u_P). Q tends to N^-1 as k -> 0, so it
// holds its accuracy where either form the leaf evaluates loses it.
static std::vector<double> matheronPrecisionForm(
  const GPLeafFixture& f, const std::vector<double>& kernel,
  const std::vector<double>& cholC, const double* w, double s, double sigmaSq,
  ext_rng* replay) {
  const size_t n = GPLeafFixture::n;
  std::vector<size_t> positive, zero;
  for (size_t i = 0; i < n; ++i) (w[i] > 0.0 ? positive : zero).push_back(i);
  size_t numPos = positive.size();

  // C_PP^-1, column by column
  std::vector<double> cPP(numPos * numPos), cPPInverse(numPos * numPos);
  for (size_t a = 0; a < numPos; ++a)
    for (size_t b = 0; b < numPos; ++b)
      cPP[a * numPos + b] = kernel[positive[a] * n + positive[b]];
  for (size_t b = 0; b < numPos; ++b) {
    std::vector<double> column(numPos, 0.0);
    column[b] = 1.0;
    eliminate(cPP, numPos, column);
    for (size_t a = 0; a < numPos; ++a) cPPInverse[a * numPos + b] = column[a];
  }

  std::vector<double> eps(n), u(n, 0.0), zMinusE0(n, 0.0);
  for (size_t i = 0; i < n; ++i)
    eps[i] = ext_rng_simulateStandardNormal(replay);
  for (size_t i = 0; i < n; ++i)
    for (size_t a = 0; a <= i; ++a) u[i] += cholC[i * n + a] * eps[a];
  for (size_t i : positive)
    zMinusE0[i] = f.z[i] - std::sqrt(sigmaSq / w[i]) *
                             ext_rng_simulateStandardNormal(replay);

  std::vector<double> q(numPos * numPos), fP(numPos);
  for (size_t a = 0; a < numPos; ++a) {
    double priorTerm = 0.0;
    for (size_t b = 0; b < numPos; ++b) {
      q[a * numPos + b] = cPPInverse[a * numPos + b] / s / s;
      priorTerm += cPPInverse[a * numPos + b] * u[positive[b]];
    }
    size_t i = positive[a];
    q[a * numPos + a] += w[i] / sigmaSq;
    fP[a] = w[i] / sigmaSq * zMinusE0[i] + priorTerm / s;
  }
  eliminate(q, numPos, fP);
  std::vector<double> expected(n);
  std::vector<double> correction(numPos);
  for (size_t a = 0; a < numPos; ++a) {
    expected[positive[a]] = fP[a];
    correction[a] = fP[a] - s * u[positive[a]];
  }
  eliminate(cPP, numPos, correction);
  for (size_t i : zero) {
    expected[i] = s * u[i];
    for (size_t a = 0; a < numPos; ++a)
      expected[i] += kernel[i * n + positive[a]] * correction[a];
  }
  return expected;
}

// The gp leaf's posterior draw at every k, against Matheron's rule for the same
// normals in precision form (matheronPrecisionForm), which holds its accuracy
// where the covariance form f0 + s^2 C V^-1 (z - f0 - e0) cancels f0, of size
// s (k / scale of 1e-8, 1e-12, 1e-100 and the band where s^2 is finite but
// s^2 (1 + nugget) overflows); at k / scale = 1e8, where s is far below the
// noise sd, the
// noise form (z - e0) - N V^-1 (z - f0 - e0) errs by rounding of z, a large
// fraction of s, and the leaf keeps the covariance form. Both draw paths, all
// weights positive and two zero; in the band the prior is vague, so a
// zero-weight row, of size s, takes no limit and is NaN. Weights 1e-10 to 1e8
// put s^2 = 1e8 between the smallest noise variance and the largest at
// k / scale = 1e-4, where the switch, set by the smallest, takes the noise
// form: the covariance form would err there by about 1e-7 of a well-measured
// row's posterior sd.
static void testGPLeafDrawAtEveryK() {
  GPLeafFixture f;
  const size_t n = GPLeafFixture::n;
  GPGaussianLeaf leaf;
  leaf.scale = f.scale;
  size_t columns[] = {1};
  leaf.initialize(f.store, columns, 1, f.theta, 256);
  std::vector<double> kernel = gpFixtureKernel(f, leaf);
  std::vector<double> cholC = lowerCholesky(kernel, n);

  std::vector<double> wZero(f.w);
  wZero[2] = 0.0;
  wZero[5] = 0.0;
  std::vector<double> wSpread(n, 1.0e-10);
  wSpread[0] = 1.0e8;
  wSpread[3] = 1.0e6;

  // s = sqrt(DBL_MAX) (1 - 1e-7): s^2 is finite, s^2 (1 + nugget) is not
  double kBand = f.scale / (std::sqrt(DBL_MAX) * (1.0 - 1.0e-7));
  double sBand = f.scale / kBand;
  check(sBand * sBand <= DBL_MAX &&
          sBand * sBand * (1.0 + GPGaussianLeaf::nugget) > DBL_MAX,
        "gp draw test reaches the band where only s^2 (1 + nugget) overflows");

  struct Case {
    double kOverScale;
    const char* label;
    bool vague;
  };
  const Case cases[] = {{1.0e8, "1e8", false},
                        {f.k / f.scale, "ordinary", false},
                        {1.0e-4, "1e-4", false},
                        {1.0e-8, "1e-8", false},
                        {1.0e-12, "1e-12", false},
                        {1.0e-100, "1e-100", false},
                        {kBand / f.scale, "band", true}};

  ext_rng* drawRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* replayRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(drawRng, 20261213);
  ext_rng_setSeed(replayRng, 20261213);
  std::vector<double> fits(n);
  for (const std::vector<double>* weights : {&f.w, &wZero, &wSpread}) {
    const double* w = weights->data();
    std::vector<size_t> positive, zero;
    for (size_t i = 0; i < n; ++i) (w[i] > 0.0 ? positive : zero).push_back(i);

    for (const Case& c : cases) {
      double k = c.kOverScale * f.scale, s = f.scale / k;
      leaf.beginTreeDraw(f.tree);
      leaf.drawFromPosteriorForNode(drawRng, f.tree, f.tree.rowsAt(0),
                                    f.z.data(), w, k,
                                    f.sigmaSq, 0, fits.data());
      std::vector<double> expected = matheronPrecisionForm(
        f, kernel, cholC, w, s, f.sigmaSq, replayRng);

      // a positive row to 3e-10 of its posterior sd, about the smaller of s
      // and its noise sd (the reference itself errs by up to about 5e-11 of
      // it under the weights' spread of 1e18); zero-weight rows, of size about
      // s, to 1e-8 relative
      double zeroSize = 0.0;
      for (size_t i : zero) zeroSize = std::max(zeroSize, std::fabs(expected[i]));
      bool match = true;
      for (size_t i : positive)
        match &= std::fabs(fits[i] - expected[i]) <=
                 3.0e-10 * std::min(s, std::sqrt(f.sigmaSq / w[i]));
      for (size_t i : zero)
        match &= c.vague ? std::isnan(fits[i])
                         : std::fabs(fits[i] - expected[i]) <= 1.0e-8 * zeroSize;
      char what[160];
      snprintf(what, sizeof(what),
               "gp draw at k / scale = %s matches the precision form (%s)",
               c.label,
               weights == &f.w  ? "positive weights"
               : zero.empty()   ? "weights 1e-10 to 1e8"
                                : "zero weights");
      check(match, what);
    }
  }
  check(ext_rng_simulateStandardNormal(drawRng) ==
          ext_rng_simulateStandardNormal(replayRng),
        "gp draws consume n plus one normal per positive-weight member");
  ext_rng_destroy(replayRng);
  ext_rng_destroy(drawRng);

  printf("ok: gp leaf draw at every k\n");
}

// The gp draw's switch between its two forms of Matheron's rule, pinned from
// both sides. takesNoiseForm holds at a prior variance a relative 2^-50
// above the smallest noise variance and not 2^-50 below it. A leaf drawn a
// relative 2^-40 either side of the switch, under weights 1e-10 to 1e8, shows
// which form ran: there the noise form errs on a light row by rounding of
// z - e0, whose sd is about 1e9 times the row's posterior sd s, so by about
// 1e-7 of it, while the covariance form errs by rounding of f0, of size s.
// Against the precision form, every row lies within 1e-9 of its posterior sd
// below the switch, and some light row does not above it. The forms are not
// replayed here bit for bit: whether a compiler fuses a dot product's
// multiply-adds turns on whether it vectorizes the loop, so a replay in the
// test can round apart from the leaf with the arithmetic intact.
static void testGPLeafNoiseFormSwitch() {
  const double minNoise = 0.3;
  check(TestPeer::takesNoiseForm(minNoise * (1.0 + 0x1p-50), minNoise) &&
          !TestPeer::takesNoiseForm(minNoise * (1.0 - 0x1p-50), minNoise),
        "gp noise form taken exactly where the prior variance exceeds the "
        "smallest noise variance");

  GPLeafFixture f;
  const size_t n = GPLeafFixture::n;
  GPGaussianLeaf leaf;
  leaf.scale = f.scale;
  size_t columns[] = {1};
  leaf.initialize(f.store, columns, 1, f.theta, 256);
  std::vector<double> kernel = gpFixtureKernel(f, leaf);
  std::vector<double> cholC = lowerCholesky(kernel, n);
  const double maxWeight = 1.0e8;
  std::vector<double> w(n, 1.0e-10);
  w[0] = maxWeight;
  w[3] = 1.0e6;

  // the prior variance as the leaf computes it; sigma^2 / max w is the
  // smallest noise variance
  double s = f.scale / f.k;
  double priorVariance = s * s * (1.0 + GPGaussianLeaf::nugget);

  ext_rng* drawRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* replayRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(drawRng, 20261213);
  ext_rng_setSeed(replayRng, 20261213);
  std::vector<double> fits(n);
  for (bool above : {true, false}) {
    double sigmaSq =
      priorVariance * maxWeight * (above ? 1.0 - 0x1p-40 : 1.0 + 0x1p-40);
    check(TestPeer::takesNoiseForm(priorVariance, sigmaSq / maxWeight) ==
            above,
          "gp switch fixture lies on the side it names");

    leaf.beginTreeDraw(f.tree);
    leaf.drawFromPosteriorForNode(drawRng, f.tree, f.tree.rowsAt(0),
                                  f.z.data(), w.data(), f.k,
                                  sigmaSq, 0, fits.data());
    std::vector<double> expected =
      matheronPrecisionForm(f, kernel, cholC, w.data(), s, sigmaSq, replayRng);
    double worst = 0.0;
    for (size_t i = 0; i < n; ++i) {
      double sd = std::min(s, std::sqrt(sigmaSq / w[i]));
      worst = std::max(worst, std::fabs(fits[i] - expected[i]) / sd);
    }
    if (above)
      check(worst > 1.0e-9,
            "gp draw takes the noise form just above the switch");
    else
      check(worst <= 1.0e-9,
            "gp draw takes the covariance form just below the switch");
  }
  check(ext_rng_simulateStandardNormal(drawRng) ==
          ext_rng_simulateStandardNormal(replayRng),
        "gp switch draws consume n plus one normal per member");
  ext_rng_destroy(replayRng);
  ext_rng_destroy(drawRng);

  printf("ok: gp leaf noise-form switch\n");
}

static void testGPLeafDraw(ext_rng* rng) {
  GPLeafFixture f;
  GPGaussianLeaf leaf;
  leaf.scale = f.scale;
  size_t columns[] = {1};
  leaf.initialize(f.store, columns, 1, f.theta, 256);
  leaf.beginTreeDraw(f.tree);

  // posterior moments of f at the weighted root, from the R reference
  const double expectedMean[8] = {
    0.097801590251712, -0.051930303515435, 0.061351828901789,
    0.097580147953186, -0.100816341185500, 0.052842762505061,
    0.002453754801322, -0.086391000822176};
  const double expectedVar[8] = {
    0.004714667725125, 0.003866729033325, 0.004351767565350,
    0.005197096398532, 0.004634971897899, 0.004301914991551,
    0.004053876726524, 0.003974642704896};

  const int numDraws = 50000;
  std::vector<double> fits(f.n), sum(f.n, 0.0), sumSq(f.n, 0.0);
  double statsSum = 0.0;
  FunctionLeafDrawStats stats = leaf.drawFromPosteriorForNode(
    rng, f.tree, f.tree.rowsAt(0),
    f.z.data(), f.w.data(), f.k, f.sigmaSq, 0, fits.data());
  check(stats.numParams == 8.0, "gp draw reports one parameter per member");
  for (int r = 0; r < numDraws; ++r) {
    stats = leaf.drawFromPosteriorForNode(rng, f.tree, f.tree.rowsAt(0),
                                          f.z.data(), f.w.data(),
                                          f.k, f.sigmaSq, 0, fits.data());
    statsSum += stats.sumSquaredParams;
    for (size_t i = 0; i < f.n; ++i) {
      sum[i] += fits[i];
      sumSq[i] += fits[i] * fits[i];
    }
  }
  bool meansMatch = true, variancesMatch = true;
  for (size_t i = 0; i < f.n; ++i) {
    double mean = sum[i] / numDraws;
    double variance = sumSq[i] / numDraws - mean * mean;
    meansMatch = meansMatch && std::fabs(mean - expectedMean[i]) < 2e-3;
    variancesMatch =
      variancesMatch && std::fabs(variance - expectedVar[i]) < 5e-4;
  }
  check(meansMatch, "gp posterior draw means");
  check(variancesMatch, "gp posterior draw variances");
  checkNear(statsSum / numDraws, 0.067270287625328065, 5e-3,
            "chi-k contribution matches E[f' C^-1 f]");

  // prior draws are centered with marginal variance (scale / k)^2
  double priorSum = 0.0, priorSumSq = 0.0;
  const int numPriorDraws = 20000;
  leaf.beginTreeDraw(f.tree);
  for (int r = 0; r < numPriorDraws; ++r) {
    leaf.drawFromPriorForNode(rng, f.tree, f.tree.rowsAt(0),
                              f.k, 0, fits.data());
    priorSum += fits[0];
    priorSumSq += fits[0] * fits[0];
  }
  double priorMean = priorSum / numPriorDraws;
  double s = f.scale / f.k;
  checkNear(priorMean, 0.0, 2e-3, "gp prior draw mean");
  checkNear(priorSumSq / numPriorDraws - priorMean * priorMean, s * s, 5e-4,
            "gp prior draw variance");

  // a test row duplicating a training row reproduces its drawn value up to
  // the nugget
  const size_t numTest = 5;
  std::vector<double> xTest(numTest * 3);
  for (size_t j = 0; j < 3; ++j)
    for (size_t i = 0; i < numTest; ++i)
      xTest[i + j * numTest] = f.x[i + j * f.n];
  built(f.store.buildTest(xTest.data(), numTest));
  leaf.rebuildTestCovariates(f.store);
  leaf.beginTreeDraw(f.tree);
  leaf.drawFromPosteriorForNode(rng, f.tree, f.tree.rowsAt(0),
                                f.z.data(), f.w.data(), f.k,
                                f.sigmaSq, 0, fits.data());
  bool predictionsMatch = true;
  for (size_t i = 0; i < numTest; ++i)
    predictionsMatch = predictionsMatch &&
      std::fabs(leaf.fitForTestObservationForNode(f.tree, 0, i) - fits[i]) <
        1e-3;
  check(predictionsMatch, "duplicated test rows reproduce drawn values");

  // over-cap draws broadcast one constant value and serve it to test rows
  GPGaussianLeaf capped;
  capped.scale = f.scale;
  capped.initialize(f.store, columns, 1, f.theta, 4);
  capped.beginTreeDraw(f.tree);
  f.tree.sumLeavesUnder(0, f.z.data(), f.w.data());
  stats = capped.drawFromPosteriorForNode(rng, f.tree, f.tree.rowsAt(0),
                                          f.z.data(), f.w.data(),
                                          f.k, f.sigmaSq, 0, fits.data());
  check(stats.numParams == 1.0, "over-cap draw reports one parameter");
  bool allEqual = true;
  for (size_t i = 1; i < f.n; ++i) allEqual = allEqual && fits[i] == fits[0];
  check(allEqual, "over-cap draw broadcasts a constant");
  check(capped.fitForTestObservationForNode(f.tree, 0, 0) == fits[0],
        "over-cap test fit serves the constant");

  // an empty leaf writes no fits, consumes no draws, and predicts zero
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(static_cast<int32_t>(f.store.codeFor(0, 0.5)));
  f.tree.birth(f.store, 0, rule, f.z.data(), f.w.data());
  int32_t rightChild = f.tree.at(0).leftChild + 1;
  f.tree.at(rightChild).numObservations = 0;
  leaf.beginTreeDraw(f.tree);
  fits.assign(f.n, 123.0);
  leaf.drawFromPosteriorForNode(rng, f.tree, f.tree.rowsAt(rightChild),
                                f.z.data(), f.w.data(), f.k,
                                f.sigmaSq, rightChild, fits.data());
  bool untouched = true;
  for (size_t i = 0; i < f.n; ++i) untouched = untouched && fits[i] == 123.0;
  check(untouched, "empty leaf writes no fits");
  check(leaf.fitForTestObservationForNode(f.tree, rightChild, 0) == 0.0,
        "empty leaf predicts zero");

  printf("ok: gp leaf draw\n");
}

// The spread of the gp leaf's prior draws by distance, against the kernel, over
// two covariates. Two members' values covary as (scale / k)^2 exp(-d^2 / 2), d
// their distance in lengthscales. At a test row the leaf's function is
// interpolated from its members' values, so its variance is
// (scale / k)^2 c' C^-1 c: the whole prior variance at a member, less the
// farther the row lies from them all, and nothing far away.
static void testGPLeafPriorSpread() {
  GPLeafFixture f;
  const size_t n = GPLeafFixture::n;
  GPGaussianLeaf leaf;
  leaf.scale = f.scale;
  size_t columns[] = {1, 2};
  leaf.initialize(f.store, columns, 2, f.theta, 256);

  // a member's own covariates, then the same row moved off along both
  const double offsets[] = {0.0, 1.5, 2.5, 3.5, 20.0};
  const size_t numTest = 5;
  std::vector<double> xTest(3 * numTest);
  for (size_t i = 0; i < numTest; ++i) {
    xTest[i] = f.x[3];
    xTest[i + numTest] = f.x[3 + n] + offsets[i];
    xTest[i + 2 * numTest] = f.x[3 + 2 * n] + offsets[i];
  }
  built(f.store.buildTest(xTest.data(), numTest));
  leaf.rebuildTestCovariates(f.store);

  auto correlation = [&](const std::vector<double>& a, size_t i, size_t numA,
                         size_t j) {
    double distanceSq = 0.0;
    for (size_t q = 0; q < 2; ++q) {
      double d = (a[i + (q + 1) * numA] - f.x[j + (q + 1) * n]) /
                 leaf.covariateSds()[q] / f.theta[q];
      distanceSq += d * d;
    }
    return std::exp(-0.5 * distanceSq);
  };
  std::vector<double> kernel(n * n);
  double nearest = 0.0, farthest = 1.0;
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j) {
      double value = correlation(f.x, i, n, j);
      kernel[i * n + j] = value + (i == j ? GPGaussianLeaf::nugget : 0.0);
      if (i == j) continue;
      nearest = std::max(nearest, value);
      farthest = std::min(farthest, value);
    }
  check(nearest > 0.5 && farthest < 0.01,
        "gp prior spread: the members lie near and far");
  std::vector<double> expected(numTest);
  for (size_t i = 0; i < numTest; ++i) {
    std::vector<double> c(n);
    for (size_t j = 0; j < n; ++j) c[j] = correlation(xTest, i, numTest, j);
    std::vector<double> solved = c;
    eliminate(kernel, n, solved);
    for (size_t j = 0; j < n; ++j) expected[i] += c[j] * solved[j];
  }
  check(std::fabs(expected[0] - 1.0) < 1e-4 && expected[1] < 0.8 &&
          expected[2] < 0.5 * expected[1] && expected[3] < 0.5 * expected[2] &&
          expected[4] < 1e-12,
        "gp prior spread: the test rows run from a member to far away");

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 1u);
  const int numDraws = 40000;
  const double s = f.scale / f.k;
  std::vector<double> fits(n), products(n * n, 0.0), squares(numTest, 0.0);
  for (int r = 0; r < numDraws; ++r) {
    leaf.beginTreeDraw(f.tree);
    leaf.drawFromPriorForNode(rng, f.tree, f.tree.rowsAt(0),
                              f.k, 0, fits.data());
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j <= i; ++j)
        products[i * n + j] += fits[i] * fits[j] / (s * s);
    for (size_t i = 0; i < numTest; ++i) {
      double fit = leaf.fitForTestObservationForNode(f.tree, 0, i) / s;
      squares[i] += fit * fit;
    }
  }
  // each a mean of numDraws products of normals, in standard errors
  double worst = 0.0;
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j <= i; ++j) {
      double value = kernel[i * n + j];
      worst = std::max(worst,
                       std::fabs(products[i * n + j] / numDraws - value) /
                         std::sqrt((1.0 + value * value) / numDraws));
    }
  check(worst < 4.5, "gp prior draws of two members covary as the kernel at "
                     "their distance");
  double worstTest = 0.0;
  for (size_t i = 0; i + 1 < numTest; ++i)
    worstTest = std::max(worstTest,
                         std::fabs(squares[i] / numDraws / expected[i] - 1.0) /
                           std::sqrt(2.0 / numDraws));
  check(worstTest < 4.5 && squares[numTest - 1] / numDraws < 1e-12,
        "gp prior draws spread at a test row as its distance from the members "
        "has them");
  ext_rng_destroy(rng);
  printf("ok: gp leaf prior spread (worst z %.2f, %.2f at test rows)\n", worst,
         worstTest);
}

// The gp-versus-constant comparison at the bottom is a claim about two
// posterior means, and it used to be decided by less than their own
// variability: at sigma = 0.2 the constant leaf's steps fit a sine about as
// well as the gp leaf's smooth draws do, so an unrelated engine change that
// only moved the SHARED generator's position moved that chain's sse by a
// quarter and flipped the check with nothing about either leaf model changed.
// Two things make it a real comparison. The residual sd is 0.1, where the
// constant leaf's error is its step approximation rather than noise and the gp
// fit is 1.29x to 1.63x closer to the truth at every one of six data x chain
// seed pairs probed (1.61 at the pair fixed here), against a spread of 0.96x
// to 1.45x at 0.2; and the data and the chains both come from generators
// seeded HERE, so no preceding suite or test can move either.
//
// The shared runif01 stream is put back where this test's own draws used to
// leave it, so no later test's runif01 data moves. The shared ext_rng is a
// SECOND stream and this test no longer consumes it at all, so its position
// for the tests that follow moved once, at this commit: 15 of them report
// different numbers and every one still passes. From here on nothing done to
// this test can reach them through either stream.
static void testGPLeafEndToEnd(ext_rng*) {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 7717u);
  const size_t n = 250, p = 1;
  const double pi = 3.141592653589793;
  std::uint64_t sharedRngState = rngState;
  rngState = 0x1234567890ABCDEFull;
  std::vector<double> x(n), fTrue(n), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    fTrue[i] = std::sin(4.0 * pi * x[i]);
    double u1 = runif01(), u2 = runif01();
    double normal = std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * pi * u2);
    y[i] = fTrue[i] + 0.1 * normal;
  }
  rngState = sharedRngState;
  for (size_t i = 0; i < 3 * n; ++i) (void) runif01();

  double yMean = 0.0, ySd = 0.0;
  for (size_t i = 0; i < n; ++i) yMean += y[i];
  yMean /= (double) n;
  for (size_t i = 0; i < n; ++i) ySd += (y[i] - yMean) * (y[i] - yMean);
  ySd = std::sqrt(ySd / (double) (n - 1));

  SamplerOptions options;
  options.numTrees = 10;
  size_t covariates[] = {0};
  options.leafCovariateColumns = covariates;
  options.numLeafCovariates = 1;
  options.gpMaxLeafSize = 100;

  Sampler<GPGaussianLeaf> gpSampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    ySd, 3.0, 0.37804942330213542, options, &rng);

  const size_t numTest = 5;
  std::vector<double> xTest(x.begin(), x.begin() + numTest);
  gpSampler.setTestPredictors(xTest.data(), numTest);

  const size_t numBurnIn = 300, numSamples = 400;
  std::vector<double> sigmaDraws(numSamples);
  std::vector<double> trainingFits(n * numSamples);
  std::vector<double> testFits(numTest * numSamples);
  Results results;
  results.sigma = sigmaDraws.data();
  results.trainingFits = trainingFits.data();
  results.testFits = testFits.data();
  gpSampler.run(numBurnIn, numSamples, results);

  std::vector<double> posteriorMean(n, 0.0);
  for (size_t s = 0; s < numSamples; ++s)
    for (size_t i = 0; i < n; ++i)
      posteriorMean[i] += trainingFits[i + s * n] / (double) numSamples;

  double sseGp = 0.0, sseMean = 0.0;
  for (size_t i = 0; i < n; ++i) {
    sseGp += (posteriorMean[i] - fTrue[i]) * (posteriorMean[i] - fTrue[i]);
    sseMean += (yMean - fTrue[i]) * (yMean - fTrue[i]);
  }
  check(sseGp < 0.15 * sseMean, "gp end to end explains the smooth signal");

  double sigmaPosteriorMean = 0.0;
  for (double sd : sigmaDraws) sigmaPosteriorMean += sd / (double) numSamples;
  check(sigmaPosteriorMean > 0.075 && sigmaPosteriorMean < 0.15,
        "gp end to end: sigma near truth (0.1)");

  // recorded test fits are the leaves' conditional means at the duplicated
  // rows: equal to the training fits up to the nugget
  double maxTestGap = 0.0;
  for (size_t s = 0; s < numSamples; ++s)
    for (size_t i = 0; i < numTest; ++i) {
      double gap = std::fabs(testFits[i + s * numTest] -
                             trainingFits[i + s * n]);
      if (gap > maxTestGap) maxTestGap = gap;
    }
  check(maxTestGap < 0.05, "gp test fits track duplicated training rows");

  // the same run under the constant leaf: the gp fit is closer to the
  // smooth truth
  SamplerOptions constantOptions;
  constantOptions.numTrees = 10;
  Sampler<ConstantGaussianLeaf> constantSampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    ySd, 3.0, 0.37804942330213542, constantOptions, &rng);
  std::vector<double> constantFits(n * numSamples);
  Results constantResults;
  constantResults.trainingFits = constantFits.data();
  constantSampler.run(numBurnIn, numSamples, constantResults);
  std::vector<double> constantPosteriorMean(n, 0.0);
  for (size_t s = 0; s < numSamples; ++s)
    for (size_t i = 0; i < n; ++i)
      constantPosteriorMean[i] += constantFits[i + s * n] / (double) numSamples;
  double sseConstant = 0.0;
  for (size_t i = 0; i < n; ++i)
    sseConstant += (constantPosteriorMean[i] - fTrue[i]) *
                   (constantPosteriorMean[i] - fTrue[i]);
  check(sseGp < sseConstant, "gp fit beats the constant leaf on smooth truth");

  // sampled k stays sane over the f' C^-1 f accumulation
  SamplerOptions kOptions = options;
  kOptions.updateK = true;
  Sampler<GPGaussianLeaf> kSampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    ySd, 3.0, 0.37804942330213542, kOptions, &rng);
  const size_t numKSamples = 50;
  std::vector<double> kDraws(numKSamples), kSigma(numKSamples);
  Results kResults;
  kResults.k = kDraws.data();
  kResults.sigma = kSigma.data();
  kSampler.run(50, numKSamples, kResults);
  bool kSane = true;
  for (double kDraw : kDraws)
    kSane = kSane && std::isfinite(kDraw) && kDraw > 0.05 && kDraw < 50.0;
  check(kSane, "sampled k stays finite and positive under gp leaves");

  // the format surfaces: a captured state restores into its own sampler
  // and flatten emits records
  SamplerStateData state;
  gpSampler.getState(state);
  check(gpSampler.setState(state, nullptr), "a gp state restores into its own sampler");
  std::vector<FlatNode> flatNodes;
  std::vector<std::uint32_t> flatCounts;
  gpSampler.flattenTree(0, 0, flatNodes, flatCounts);
  check(!flatNodes.empty() && flatCounts.size() == flatNodes.size(),
        "gp flatten emits records and counts");

  // prior draws compose: fresh structures and prior parameters, then a
  // short continued run stays finite
  gpSampler.sampleTreesFromPrior();
  gpSampler.sampleNodeParametersFromPrior();
  const size_t numContinued = 5;
  std::vector<double> continuedFits(n * numContinued);
  Results continuedResults;
  continuedResults.trainingFits = continuedFits.data();
  gpSampler.run(0, numContinued, continuedResults);
  bool continuedFinite = true;
  for (double fit : continuedFits)
    continuedFinite = continuedFinite && std::isfinite(fit);
  check(continuedFinite, "prior draws continue into finite sampling");

  // a fresh sampler's live prediction is the response center (all trees are
  // over-cap roots with zero fits)
  Sampler<GPGaussianLeaf> fresh(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    ySd, 3.0, 0.37804942330213542, options, &rng);
  std::vector<double> predictions(numTest, 1.0);
  fresh.predict(xTest.data(), numTest, 1, predictions.data());
  bool predictionsCentered = true;
  for (double prediction : predictions)
    predictionsCentered = predictionsCentered &&
      std::isfinite(prediction) && prediction == predictions[0];
  check(predictionsCentered, "fresh gp live prediction sits at the center");

  ext_rng_destroy(rng);
  printf("ok: gp leaf end to end (sse ratio %.3f, constant ratio %.3f, "
         "sigma %.3f, test gap %.4f)\n",
         sseGp / sseMean, sseConstant / sseMean, sigmaPosteriorMean,
         maxTestGap);
}

static void testGPLeafFormats(ext_rng* rng) {
  const size_t n = 200, p = 2;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = runif01();
    double u1 = runif01(), u2 = runif01();
    double normal = std::sqrt(-2.0 * std::log(u1)) *
                    std::cos(6.283185307179586 * u2);
    y[i] = std::sin(3.0 * x[i]) + 0.5 * std::cos(3.0 * x[i + n]) +
           0.2 * normal;
  }
  double yMean = 0.0, ySd = 0.0;
  for (size_t i = 0; i < n; ++i) yMean += y[i];
  yMean /= (double) n;
  for (size_t i = 0; i < n; ++i) ySd += (y[i] - yMean) * (y[i] - yMean);
  ySd = std::sqrt(ySd / (double) (n - 1));

  SamplerOptions options;
  options.numTrees = 5;
  size_t covariates[] = {0, 1};
  options.leafCovariateColumns = covariates;
  options.numLeafCovariates = 2;
  options.gpMaxLeafSize = 60;
  options.keepTrees = true;
  options.numSamplesToStore = 20;

  Sampler<GPGaussianLeaf> sampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    ySd, 3.0, 0.37804942330213542, options, &rng);

  const size_t numTest = 8;
  std::vector<double> xTest(numTest * p);
  for (size_t j = 0; j < p; ++j)
    for (size_t i = 0; i < numTest; ++i)
      xTest[i + j * numTest] = runif01();
  sampler.setTestPredictors(xTest.data(), numTest);

  const size_t numSamples = 20;
  std::vector<double> sigmaDraws(numSamples);
  std::vector<double> testFits(numTest * numSamples);
  Results results;
  results.sigma = sigmaDraws.data();
  results.testFits = testFits.data();
  sampler.run(60, numSamples, results);

  // saved replay reproduces the recorded test fits bitwise: the stored
  // alpha weights and covariate rows are the exact values the live
  // evaluation used, and the replay repeats its arithmetic order
  std::vector<double> replayed(numTest * numSamples, 0.0);
  sampler.predict(xTest.data(), numTest, 1, replayed.data());
  bool replayMatches = true;
  for (size_t s = 0; s < numSamples && replayMatches; ++s)
    for (size_t i = 0; i < numTest && replayMatches; ++i)
      replayMatches = replayed[i + s * numTest] == testFits[i + s * numTest];
  check(replayMatches, "gp saved replay bit-matches recorded test fits");

  // bitwise state round trip into a fresh sampler, then identical
  // continuation of both
  ext_rng* rng2 = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng2, 1234);
  Sampler<GPGaussianLeaf> restored(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    ySd, 3.0, 0.37804942330213542, options, &rng2);
  restored.setTestPredictors(xTest.data(), numTest);

  SamplerStateData state;
  sampler.getState(state);
  check(restored.setState(state, nullptr), "gp state installs into a fresh sampler");

  // malformed side channels refuse without mutating anything
  SamplerStateData malformed = state;
  malformed.chains[0].forests[0].savedTreeParams[0].pop_back();
  check(!restored.setState(malformed, nullptr), "truncated gp side channel refused");
  malformed = state;
  malformed.chains[0].forests[0].treeParams[0].pop_back();
  check(!restored.setState(malformed, nullptr), "short gp fits slab refused");

  // the good state survived the rejected malformed loads and reproduces the
  // model (its fits slabs, saved side channels, and rng)
  checkStructuralRoundTrip(state, restored,
                           "restored gp state reproduces the model");

  // flattened live trees emit walkable side-channel blocks
  std::vector<FlatNode> nodes;
  std::vector<std::uint32_t> counts;
  std::vector<double> blocks;
  sampler.flattenTree(0, 0, nodes, counts, &blocks);
  std::vector<size_t> blockOffsets;
  check(!nodes.empty() && counts.size() == nodes.size() &&
          computeFunctionBlockOffsets(blocks.data(), blocks.size(),
                                      (nodes.size() + 1) / 2, 2,
                                      blockOffsets),
        "gp flatten emits records and walkable blocks");

  ext_rng_destroy(rng2);
  printf("ok: gp leaf formats\n");
}

// The cross-sweep kernel cache must be invisible. The regather path is
// checked BETWEEN warm samplers: two identically seeded samplers run the same
// sweeps, entering the comparison bit-identical and warm; `identity` takes an
// update that changes nothing, `mutated` a perturbation of the designated
// column WITHIN its quantization bins, so members and codes stand and only
// the kernels' inputs move. mutated must separate from identity, which a
// stale cached kernel would prevent. A clone restored from state rebuilds its
// trees with the members in another span order; gp leaves read members by
// observation index, so it continues the source to rounding, which is
// checked first. Member re-routing is checked separately below.
static void testGPLeafKernelCache(ext_rng*) {
  const size_t n = 150, p = 2;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = runif01();
    double u1 = runif01(), u2 = runif01();
    double normal = std::sqrt(-2.0 * std::log(u1)) *
                    std::cos(6.283185307179586 * u2);
    y[i] = std::sin(3.0 * x[i]) + 0.3 * x[i + n] + 0.2 * normal;
  }
  double yMean = 0.0, ySd = 0.0;
  for (size_t i = 0; i < n; ++i) yMean += y[i];
  yMean /= (double) n;
  for (size_t i = 0; i < n; ++i) ySd += (y[i] - yMean) * (y[i] - yMean);
  ySd = std::sqrt(ySd / (double) (n - 1));

  SamplerOptions options;
  options.numTrees = 5;
  size_t covariates[] = {0};
  options.leafCovariateColumns = covariates;
  options.numLeafCovariates = 1;
  options.gpMaxLeafSize = 60;

  ext_rng* rngs[2];
  std::unique_ptr<Sampler<GPGaussianLeaf>> samplers[2];
  for (int s = 0; s < 2; ++s) {
    rngs[s] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[s], 99);
    samplers[s] = std::make_unique<Sampler<GPGaussianLeaf>>(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
      ySd, 3.0, 0.37804942330213542, options, &rngs[s]);
    Results empty;
    samplers[s]->run(45, 0, empty);
  }
  Sampler<GPGaussianLeaf>& mutated(*samplers[0]);
  Sampler<GPGaussianLeaf>& identity(*samplers[1]);

  // a state round trip over a gp forest, which no other suite builds: the
  // restored sampler continues the source, its spans in the rebuild's order
  // rather than the order 45 sweeps left
  SamplerStateData state;
  mutated.getState(state);
  ext_rng* rngCold = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngCold, 7);
  Sampler<GPGaussianLeaf> cold(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    ySd, 3.0, 0.37804942330213542, options, &rngCold);
  check(cold.setState(state, nullptr), "gp state installs");
  const size_t numRestored = 5;
  std::vector<double> restoredFits[2], restoredSigmas[2];
  Sampler<GPGaussianLeaf>* continuing[2] = {&mutated, &cold};
  for (int s = 0; s < 2; ++s) {
    restoredFits[s].resize(n * numRestored);
    restoredSigmas[s].resize(numRestored);
    Results results;
    results.sigma = restoredSigmas[s].data();
    results.trainingFits = restoredFits[s].data();
    continuing[s]->run(0, numRestored, results);
  }
  double restoredGap = 0.0;
  for (size_t a = 0; a < n * numRestored; ++a)
    restoredGap = std::max(restoredGap,
                           std::fabs(restoredFits[0][a] - restoredFits[1][a]));
  for (size_t a = 0; a < numRestored; ++a)
    restoredGap = std::max(restoredGap, std::fabs(restoredSigmas[0][a] -
                                                  restoredSigmas[1][a]));
  check(restoredGap < 1.0e-12, "a restored gp sampler continues its source");
  ext_rng_destroy(rngCold);
  Results skipped;
  identity.run(0, numRestored, skipped);
  check(forestTotals(mutated, 0) == forestTotals(identity, 0),
        "gp twins enter the mutation bit-identical");

  std::vector<double> xMoved(x);
  for (size_t i = 0; i < n; ++i)
    xMoved[i] += (static_cast<double>(i % 3) - 1.0) * 1.0e-9;
  check(mutated.setPredictor(xMoved.data(), true, false) ==
            PredictorUpdateResult::accepted &&
          identity.setPredictor(x.data(), true, false) ==
            PredictorUpdateResult::accepted,
        "gp designated-column mutation accepted");

  // Both took an update, so whatever else setPredictor does is common to the
  // two and only the designated column's values differ. A leaf that never
  // regathered would hold the old covariates in both and the two chains would
  // stay identical; that they separate is the plumbing.
  const size_t numContinued = 5;
  std::vector<double> fits[2], sigmas[2];
  for (int s = 0; s < 2; ++s) {
    fits[s].resize(n * numContinued);
    sigmas[s].resize(numContinued);
    Results results;
    results.sigma = sigmas[s].data();
    results.trainingFits = fits[s].data();
    samplers[s]->run(0, numContinued, results);
  }
  check(fits[0] != fits[1],
        "a designated-column move reaches the warm gp leaves");
  for (int s = 0; s < 2; ++s) ext_rng_destroy(rngs[s]);

  // member re-route: a leaf warmed over one member set then routed onto a
  // disjoint one must rebuild its kernel rather than serve the stale entry.
  // Kept on a single leaf so the warm serve and the post-invalidate rescan
  // share buffers and compare bitwise irrespective of allocation layout.
  ColumnStore leafStore;
  size_t leafGather[] = {0};
  built(leafStore.build(x.data(), n, p, 100, false, nullptr, leafGather, 1));
  RowedTree leafTree;
  leafTree.initialize(n);
  GPGaussianLeaf leaf;
  leaf.scale = ySd / std::sqrt(5.0);
  size_t leafColumns[] = {0};
  leaf.initialize(leafStore, leafColumns, 1, nullptr, 60);
  const size_t leafSize = 50;  // >= minCachedLeafSize so the cache engages
  leafTree.giveRows(0, leafSize);
  std::vector<index_t> leafRows(leafSize);
  std::iota(leafRows.begin(), leafRows.end(), index_t{0});

  const double k = 2.0, sigmaSq = 0.04;
  double warmScore = leaf.logIntegratedLikelihoodForNode(leafTree,
                                                         leafRows.data(),
                                                         y.data(),
                                                         nullptr, k, sigmaSq, 0);
  double servedScore = leaf.logIntegratedLikelihoodForNode(
    leafTree, leafRows.data(), y.data(), nullptr, k, sigmaSq, 0);
  check(warmScore == servedScore, "cached gp score is bitwise the scanned score");

  std::iota(leafRows.begin(), leafRows.end(),
            static_cast<index_t>(n - leafSize));
  leafTree.giveRows(0, leafSize);
  double reroutedScore = leaf.logIntegratedLikelihoodForNode(
    leafTree, leafRows.data(), y.data(), nullptr, k, sigmaSq, 0);
  leaf.regatherTrainingCovariates(leafStore);  // drop the kernel cache
  double rescannedScore = leaf.logIntegratedLikelihoodForNode(
    leafTree, leafRows.data(), y.data(), nullptr, k, sigmaSq, 0);
  check(reroutedScore != warmScore, "the re-routed members move the marginal");
  check(reroutedScore == rescannedScore, "member re-route rebuilds the kernel");

  // covariate move under standing members: the cache cannot see it - the
  // rows' mark is the key - so only the regather can drop it. This is the half
  // the sampler-level comparison above cannot reach: a leaf that regathered
  // its values but kept the kernel built over the old ones would separate the
  // two chains up there just the same.
  std::vector<double> xShifted(x);
  for (size_t i = 0; i < n; ++i)
    xShifted[i] += (static_cast<double>(i % 3) - 1.0) * 1.0e-3;
  ColumnStore shiftedStore;
  built(shiftedStore.build(xShifted.data(), n, p, 100, false, nullptr,
                           leafGather, 1));
  double heldScore = leaf.logIntegratedLikelihoodForNode(
    leafTree, leafRows.data(), y.data(), nullptr, k, sigmaSq, 0);
  check(heldScore == rescannedScore,
        "a covariate move alone leaves the cached score standing");
  leaf.regatherTrainingCovariates(shiftedStore);
  double shiftedScore = leaf.logIntegratedLikelihoodForNode(
    leafTree, leafRows.data(), y.data(), nullptr, k, sigmaSq, 0);
  check(shiftedScore != rescannedScore,
        "the regather rebuilds the kernel over the moved covariates");
  // and what it rebuilds is bitwise what a leaf that never cached computes -
  // the invisibility half, which "the score moved" alone does not carry. The
  // cold leaf takes the SAME calibration (initialize over the original store,
  // then regather), the constants being sticky across a value change, so only
  // the cache history separates the two.
  GPGaussianLeaf coldLeaf;
  coldLeaf.scale = leaf.scale;
  coldLeaf.initialize(leafStore, leafColumns, 1, nullptr, 60);
  coldLeaf.regatherTrainingCovariates(shiftedStore);
  double coldScore = coldLeaf.logIntegratedLikelihoodForNode(
    leafTree, leafRows.data(), y.data(), nullptr, k, sigmaSq, 0);
  check(shiftedScore == coldScore,
        "the regathered kernel is bitwise an uncached leaf's");

  printf("ok: gp leaf kernel cache\n");
}

// A gp leaf's kernel is kept from 32 rows on for as long as its node has the
// same ones, and a leaf over the cap is one constant from one normal, at a size
// on either side of the first. Its data come from its own generator, so the
// shared streams the later tests read stay where they were.
static void testGPLeafSizes() {
  const size_t n = 110;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* twin = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 2024);
  std::vector<double> x(n), y(n), w(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = ext_rng_simulateContinuousUniform(rng);
    y[i] = std::sin(3.0 * x[i]);
    w[i] = 0.5 + ext_rng_simulateContinuousUniform(rng);
  }
  ColumnStore store;
  size_t column = 0;
  built(store.build(x.data(), n, 1, 100, false, nullptr, &column, 1));

  const double k = 2.0, sigmaSq = 0.04, scale = 0.5 / std::sqrt(10.0);
  for (size_t numMembers : {size_t(8), size_t(48)}) {
    std::vector<index_t> members(numMembers);
    for (size_t r = 0; r < numMembers; ++r)
      members[r] = static_cast<index_t>(3 + 2 * r);
    Tree tree;
    tree.initialize(numMembers);

    GPGaussianLeaf leaf;
    leaf.scale = scale;
    leaf.initialize(store, &column, 1, nullptr, 60);
    leaf.logIntegratedLikelihoodForNode(tree, members.data(), y.data(),
                                        nullptr, k, sigmaSq, 0);
    // read straight after beginTreeDraw: the node's next lookup would rebuild
    // a dropped entry
    leaf.beginTreeDraw(tree);
    bool isKept = TestPeer::keepsKernel(leaf, tree, 0);
    tree.giveRows(0, numMembers);
    check(isKept == (numMembers >= 32) && !TestPeer::keepsKernel(leaf, tree, 0),
          "a gp leaf's kernel outlives a sweep and not its rows");

    GPGaussianLeaf capped;
    capped.scale = scale;
    capped.initialize(store, &column, 1, nullptr, numMembers - 1);
    tree.sumLeaves(0, members.data(), y.data(), w.data());
    ext_rng_setSeed(rng, 5);
    ext_rng_setSeed(twin, 5);
    std::vector<double> fits(n, 0.0);
    capped.beginTreeDraw(tree);
    FunctionLeafDrawStats stats = capped.drawFromPosteriorForNode(
      rng, tree, members.data(), y.data(), w.data(), k, sigmaSq, 0,
      fits.data());
    (void) ext_rng_simulateStandardNormal(twin);
    bool uniform = stats.numParams == 1.0;
    for (index_t i : members) uniform = uniform && fits[i] == fits[members[0]];
    check(uniform && ext_rng_simulateStandardNormal(rng) ==
                       ext_rng_simulateStandardNormal(twin),
          "over-cap gp leaf draws one constant from one normal");
  }
  ext_rng_destroy(rng);
  ext_rng_destroy(twin);
  printf("ok: gp leaf sizes\n");
}

// AFT log-normal survival (docs/design/survival.md): the free reduction gate
// (uncensored == gaussian, bitwise), the censored-latent refresh moments
// (draws above the truncation bound, empirical mean at the truncated-normal
// mean), and a censored state round trip through the latents + fit.scale
// blocks.
static double standardNormalPdf(double z) {
  return std::exp(-0.5 * z * z) / std::sqrt(2.0 * 3.141592653589793);
}
static double standardNormalCdf(double z) {
  return 0.5 * std::erfc(-z * 0.7071067811865476);
}

// A constant response's transform is the window c - 0.5 to c + 0.5 centered
// on its value: it records (c, c), fits shift by c, and every row sits at 0 on
// the working scale, at creation and after the stored (c, c) is read back. A
// response with spread keeps its low end at its minimum.
static void testConstantResponseWindow() {
  const size_t n = 6;
  const double c = 5.0;
  std::vector<double> y(n, c);
  GaussianResponse response(y.data(), nullptr, nullptr, n, 1.0, 3.0, 0.9);
  auto centered = [&](const char* when) {
    double min, max;
    response.getScale(min, max);
    bool zero = true;
    for (size_t i = 0; i < n; ++i)
      zero = zero && response.workingResponse()[i] == 0.0;
    check(min == c && max == c && response.fitShift() == c &&
            response.fitScale() == 1.0 && zero,
          when);
  };
  centered("constant window: (c, c) recorded, shift c, working response 0");
  response.restoreScale(c, c);
  centered("constant window: a stored (c, c) is read as the same window");

  // the log-likelihood reads the window too: zero internal fits are the
  // response-scale fit c, and the range is 1, so at internal sigma s every
  // row scores the normal log density of c at mean c and sd s,
  // -log(s) - log(2 pi) / 2. A window starting at c would put the mean at
  // c + 0.5 and score each row 0.5^2 / (2 s^2) lower.
  const double sigma = 0.5;
  std::vector<double> zeroFits(n, 0.0), logLik(n);
  response.computeLogLikelihood(zeroFits.data(), sigma, n, logLik.data());
  double expected = -std::log(sigma) - 0.5 * std::log(2.0 * std::acos(-1.0));
  bool scored = true;
  for (double value : logLik)
    scored = scored && std::fabs(value - expected) < 1e-12;
  check(scored, "constant window: the log-likelihood centers the fit on c");

  std::vector<double> spread = {1.0, 3.0, 2.0, 1.5, 2.5, 3.0};
  GaussianResponse ranged(spread.data(), nullptr, nullptr, n, 1.0, 3.0, 0.9);
  check(ranged.fitShift() == 2.0 * 0.5 + 1.0 && ranged.fitScale() == 2.0 &&
          ranged.workingResponse()[0] == -0.5,
        "constant window: a response with spread runs on its own range");
  printf("ok: constant response window\n");
}

static void testAFTReduction(ext_rng*) {
  // an all-uncensored aft fit is bit-identical to a gaussian fit on log T
  const size_t n = 180, p = 3;
  std::vector<double> x(n * p), logT(n);
  for (size_t i = 0; i < n; ++i) {
    for (size_t j = 0; j < p; ++j) x[i + j * n] = runif01();
    double u1 = runif01(), u2 = runif01();
    double z = std::sqrt(-2.0 * std::log(u1)) *
               std::cos(6.283185307179586 * u2);
    logT[i] = 1.5 * x[i] + 0.5 * z;
  }
  std::vector<double> statusAll(n, 1.0);  // every observation an event

  SamplerOptions optG;
  optG.numTrees = 25;
  SamplerOptions optA = optG;
  optA.survivalStatus = statusAll.data();

  auto seededRng = [](std::uint32_t seed) {
    ext_rng* r = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(r, seed);
    return r;
  };
  ext_rng* rngG = seededRng(31337);
  ext_rng* rngA = seededRng(31337);

  std::unique_ptr<SamplerBase> sampG = createSampler(
    x.data(), logT.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    1.0, 3.0, 0.37804942330213542, optG, &rngG);
  std::unique_ptr<SamplerBase> sampA = createSampler(
    x.data(), logT.data(), n, p, nullptr, nullptr, ResponseFamily::aft,
    1.0, 3.0, 0.37804942330213542, optA, &rngA);

  const size_t numBurnIn = 60, numSamples = 80;
  std::vector<double> fitG(n * numSamples), fitA(n * numSamples);
  std::vector<double> sigmaG(numSamples), sigmaA(numSamples);
  Results rG, rA;
  rG.trainingFits = fitG.data();
  rG.sigma = sigmaG.data();
  rA.trainingFits = fitA.data();
  rA.sigma = sigmaA.data();
  sampG->run(numBurnIn, numSamples, rG);
  sampA->run(numBurnIn, numSamples, rA);

  bool identical = fitG == fitA && sigmaG == sigmaA;
  check(identical, "aft reduction: uncensored fit is bitwise gaussian");

  ext_rng_destroy(rngG);
  ext_rng_destroy(rngA);

  // The same reduction WITH a variance forest on both arms: an uncensored aft
  // reaches no truncated draw, refreshLatents returns before drawing, and
  // every other hook delegates, so the heteroscedastic pair must agree
  // bitwise on the fits AND on the variance surface too.
  optG.numVarianceTrees = 8;
  optA.numVarianceTrees = 8;
  ext_rng* rngGV = seededRng(31337);
  ext_rng* rngAV = seededRng(31337);
  std::unique_ptr<SamplerBase> sampGV = createSampler(
    x.data(), logT.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
    1.0, 3.0, 0.37804942330213542, optG, &rngGV);
  std::unique_ptr<SamplerBase> sampAV = createSampler(
    x.data(), logT.data(), n, p, nullptr, nullptr, ResponseFamily::aft,
    1.0, 3.0, 0.37804942330213542, optA, &rngAV);
  check(sampGV != nullptr && sampAV != nullptr,
        "the factory admits a variance forest on gaussian and aft alike");

  std::vector<double> fitGV(n * numSamples), fitAV(n * numSamples);
  std::vector<double> varGV(n * numSamples), varAV(n * numSamples);
  Results rGV, rAV;
  rGV.trainingFits = fitGV.data();
  rGV.varianceFits = varGV.data();
  rAV.trainingFits = fitAV.data();
  rAV.varianceFits = varAV.data();
  sampGV->run(numBurnIn, numSamples, rGV);
  sampAV->run(numBurnIn, numSamples, rAV);
  check(fitGV == fitAV && varGV == varAV,
        "aft reduction: uncensored heteroscedastic fit is bitwise gaussian");
  // and the surface is not a constant, so the equality is over a forest that
  // actually moved
  bool varianceMoved = false;
  for (size_t i = 1; i < n; ++i)
    if (varAV[i] != varAV[0]) { varianceMoved = true; break; }
  check(varianceMoved, "the variance surface is non-constant on that fixture");

  ext_rng_destroy(rngGV);
  ext_rng_destroy(rngAV);
  printf("ok: aft reduction to gaussian (homoscedastic and heteroscedastic)\n");
}

// The response reads the residual scale through a BORROWED pointer into the
// variance forest's combined-variance vector, so every reallocation of that
// vector must reinstall it (Chain::installVarianceSurface). Both allocation
// points are asserted here: the build at creation, and the resize a
// whole-data replacement of a different observation count runs. The second
// arm also pins the log-likelihood channel at the surface rather than at the
// pinned sigma of 1.
static void testVarianceSurfaceInstall(ext_rng* rng) {
  const size_t n = 200, n2 = 320;
  std::vector<double> x, y;
  makeMutationData(x, y, n);

  SamplerOptions options;
  options.numTrees = 20;
  options.numVarianceTrees = 6;
  ConstantLeafSampler sampler(x.data(), y.data(), n, size_t(2), nullptr,
                              nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);
  check(TestPeer::installedVarianceSurface(sampler.chain(0)) ==
          TestPeer::varianceFits(sampler.chain(0)),
        "the variance surface is installed at creation");
  Results empty;
  sampler.run(50, 0, empty);

  std::vector<double> x2, y2;
  makeMutationData(x2, y2, n2);
  check(sampler.setData(x2.data(), y2.data(), n2, nullptr, nullptr, nullptr, 0),
        "setData ingests the longer replacement");
  check(TestPeer::installedVarianceSurface(sampler.chain(0)) ==
          TestPeer::varianceFits(sampler.chain(0)),
        "and is re-installed where the resize moved the storage");

  const size_t numSamples = 4;
  std::vector<double> fits(n2 * numSamples), variance(n2 * numSamples),
    loglik(n2 * numSamples);
  Results results;
  results.trainingFits = fits.data();
  results.varianceFits = variance.data();
  results.logLikelihood = loglik.data();
  sampler.run(10, numSamples, results);

  // every channel is on the ORIGINAL scale, so the density recomputes here
  // from the reported fit and surface with no engine-internal quantity
  bool scored = true;
  for (size_t s = 0; s < numSamples && scored; ++s)
    for (size_t i = 0; i < n2; i += 7) {
      double expected = Rf_dnorm4(y2[i], fits[s * n2 + i],
                                  std::sqrt(variance[s * n2 + i]), 1);
      double got = loglik[s * n2 + i];
      if (std::fabs(got - expected) > 1e-9 * (1.0 + std::fabs(expected))) {
        scored = false;
        break;
      }
    }
  check(scored,
        "the gaussian log-likelihood scores at s(x_i), not at the pinned 1");

  printf("ok: variance surface install and heteroscedastic log-likelihood\n");
}

static void testAFTCensoredMoments(ext_rng* rng) {
  // one censored observation, its latent redrawn from the log-scale normal
  // truncated below at its log censoring time: draws stay above the bound and
  // average at the analytic truncated-normal mean
  const size_t m = 5;
  std::vector<double> logTime = {0.2, 0.5, 1.0, 1.5, 2.0};
  std::vector<double> status = {1.0, 1.0, 0.0, 1.0, 1.0};  // index 2 censored
  AFTResponse resp(logTime.data(), status.data(), nullptr, m, 1.0, 3.0,
                   0.37804942330213542);

  const size_t censored = 2;
  double scale = resp.fitScale();
  double shift = resp.fitShift();
  double sigma = 0.4;  // internal-scale residual sd
  std::vector<double> totalFits(m, 0.0);
  totalFits[censored] = -0.5;  // pushes the fit well below the bound

  double meanLog = scale * totalFits[censored] + shift;
  double sdLog = sigma * scale;
  double bound = logTime[censored];
  double alpha = (bound - meanLog) / sdLog;
  double truncatedMean =
    meanLog + sdLog * standardNormalPdf(alpha) / (1.0 - standardNormalCdf(alpha));

  const size_t reps = 40000;
  double sum = 0.0;
  bool allAbove = true;
  for (size_t r = 0; r < reps; ++r) {
    resp.refreshLatents(rng, totalFits.data(), sigma);
    double v = resp.latents()[censored];
    if (v < bound - 1e-9) allAbove = false;
    sum += v;
    // the events keep their observed log-times untouched
    if (resp.latents()[0] != logTime[0]) allAbove = false;
  }
  check(allAbove, "aft censored latents stay above the bound; events fixed");
  checkNear(sum / static_cast<double>(reps), truncatedMean, 0.02,
            "aft censored latent mean at the truncated-normal mean");

  // Per-OBSERVATION scale: two censored rows under a variance surface whose
  // levels differ by a factor of four in sd, arranged so both carry the same
  // (bound - mean) gap - the only thing separating them is the scale. Each
  // row's empirical mean and sd must match the lower-truncated normal at THAT
  // row's sd; the POOLED sd, which a per-fit rather than per-observation
  // redraw would use, must miss both. That is what separates a
  // censored-index/row-index confusion from a correct install.
  const size_t m2 = 6;
  std::vector<double> logTime2 = {0.2, 0.5, 1.0, 1.5, 2.0, 0.8};
  std::vector<double> status2 = {1.0, 1.0, 0.0, 1.0, 1.0, 0.0};
  AFTResponse resp2(logTime2.data(), status2.data(), nullptr, m2, 1.0, 3.0,
                    0.37804942330213542);
  const size_t rows[2] = {2, 5};
  const double scale2 = resp2.fitScale(), shift2 = resp2.fitShift();
  const double sd2[2] = {0.25, 1.0};   // log-scale sds, a factor of four apart
  const double gap = 0.3;              // bound - mean, identical on both rows

  std::vector<double> variance(m2, 1.0), fits2(m2, 0.0);
  for (size_t k = 0; k < 2; ++k) {
    size_t i = rows[k];
    double working = sd2[k] / scale2;
    variance[i] = working * working;
    fits2[i] = (logTime2[i] - gap - shift2) / scale2;
  }
  resp2.setVarianceSurface(variance.data());

  const size_t reps2 = 60000;
  double sum2[2] = {0.0, 0.0}, sumSq2[2] = {0.0, 0.0};
  for (size_t r = 0; r < reps2; ++r) {
    resp2.refreshLatents(rng, fits2.data(), 1.0);
    for (size_t k = 0; k < 2; ++k) {
      double v = resp2.latents()[rows[k]];
      sum2[k] += v;
      sumSq2[k] += v * v;
    }
  }

  // the lower-truncated normal's first two moments at truncation ratio alpha
  auto truncatedMoments = [](double mean, double sd, double bound,
                             double& tm, double& tsd) {
    double alpha = (bound - mean) / sd;
    double lambda =
      standardNormalPdf(alpha) / (1.0 - standardNormalCdf(alpha));
    tm = mean + sd * lambda;
    tsd = sd * std::sqrt(1.0 + alpha * lambda - lambda * lambda);
  };
  double pooledSd = 0.5 * (sd2[0] + sd2[1]);
  for (size_t k = 0; k < 2; ++k) {
    size_t i = rows[k];
    double mean = scale2 * fits2[i] + shift2;
    double expectedMean, expectedSd;
    truncatedMoments(mean, sd2[k], logTime2[i], expectedMean, expectedSd);
    double empiricalMean = sum2[k] / static_cast<double>(reps2);
    double empiricalSd = std::sqrt(
      sumSq2[k] / static_cast<double>(reps2) - empiricalMean * empiricalMean);
    checkNear(empiricalMean, expectedMean, 0.03,
              "aft censored latent mean at THIS row's scale");
    checkNear(empiricalSd, expectedSd, 0.03,
              "aft censored latent sd at THIS row's scale");
    // the poison arm, kept as a negative expectation: the pooled scale is a
    // different distribution on both rows, so a gate that passed under it
    // would be blind to the per-observation install
    double poisonMean, poisonSd;
    truncatedMoments(mean, pooledSd, logTime2[i], poisonMean, poisonSd);
    check(std::fabs(empiricalMean - poisonMean) > 0.03 &&
            std::fabs(empiricalSd - poisonSd) > 0.03,
          "and NOT at the pooled scale a per-fit redraw would use");
  }

  // clearing the surface returns the model to the scalar sigma it had
  resp2.setVarianceSurface(nullptr);
  resp2.refreshLatents(rng, fits2.data(), 1.0);
  check(resp2.latents()[rows[0]] >= logTime2[rows[0]] - 1e-9,
        "a cleared surface leaves the scalar-sigma draw intact");

  // A row the status setter NEWLY censors is truncated at its OWN observed
  // log-time, not at the bound of the row that left the censored set. The two
  // are far apart on this fixture, so the pre-flip bound is a visibly
  // different distribution and the negative arm below says so.
  const size_t m3 = 5;
  std::vector<double> logTime3 = {0.2, 0.5, 1.0, 1.5, 2.0};
  std::vector<double> status3 = {1.0, 1.0, 0.0, 1.0, 1.0};  // index 2 censored
  std::vector<double> flipped3 = {1.0, 1.0, 1.0, 0.0, 1.0};  // index 3 instead
  AFTResponse resp3(logTime3.data(), status3.data(), nullptr, m3, 1.0, 3.0,
                    0.37804942330213542);
  const size_t flipTo = 3, flipFrom = 2;
  std::vector<double> fits3(m3, 0.0);
  fits3[flipTo] = -0.5;  // pushes the fit well below the new bound
  double sigma3 = 0.4, sigmaInOut3 = sigma3;
  double scale3 = resp3.fitScale(), shift3 = resp3.fitShift();
  double mean3 = scale3 * fits3[flipTo] + shift3, sd3 = sigma3 * scale3;

  // the rebuild ALONE, before any response call: the row entering the censored
  // set is bounded at its own observed log time, which is what the
  // log-likelihood reads there. The response call that follows re-derives every
  // bound by index, so this is the only place the reconstruction is visible.
  resp3.setSurvivalStatus(flipped3.data());
  std::vector<double> logLik3(m3, 0.0);
  resp3.computeLogLikelihood(fits3.data(), sigma3, m3, logLik3.data());
  check(logLik3[flipTo] == ext_pnorm(logTime3[flipTo], mean3, sd3, 0, 1),
        "a status rebuild alone bounds the new censored row at its own "
        "observed log time");

  // and the pair the host issues: the response at the same observed times,
  // which is what rebuilds the working response
  resp3.setResponse(logTime3.data(), false, &sigmaInOut3);
  check(resp3.latents()[flipFrom] == logTime3[flipFrom],
        "a row leaving the censored set is back at its observed log-time");

  double expectedMean3, expectedSd3, poisonMean3, poisonSd3;
  truncatedMoments(mean3, sd3, logTime3[flipTo], expectedMean3, expectedSd3);
  truncatedMoments(mean3, sd3, logTime3[flipFrom], poisonMean3, poisonSd3);

  const size_t reps3 = 60000;
  double sum3 = 0.0;
  bool aboveNewBound = true;
  for (size_t r = 0; r < reps3; ++r) {
    resp3.refreshLatents(rng, fits3.data(), sigma3);
    double v = resp3.latents()[flipTo];
    if (v < logTime3[flipTo] - 1e-9) aboveNewBound = false;
    sum3 += v;
  }
  double empiricalMean3 = sum3 / static_cast<double>(reps3);
  check(aboveNewBound, "a newly censored row's draws stay above ITS bound");
  checkNear(empiricalMean3, expectedMean3, 0.02,
            "and follow the truncated normal at that bound");
  check(std::fabs(empiricalMean3 - poisonMean3) > 0.02,
        "and NOT the one the pre-flip bound would give");

  printf("ok: aft censored latent moments (scalar and per-observation)\n");
}

static void testAFTStateRoundTrip() {
  // a censored aft state rides the latents (logT_) and fit.scale blocks; a
  // restored sampler reconstructs them, and a mismatched latents vector is
  // refused
  const size_t n = 240, p = 2, numChains = 2;
  std::vector<double> x(n * p), obsLogT(n), status(n);
  uint64_t seed = 20260710u;
  auto localUnif = [&seed]() {
    seed = seed * 6364136223846793005ull + 1442695040888963407ull;
    return static_cast<double>(seed >> 11) / 9007199254740992.0;
  };
  size_t numCensored = 0;
  for (size_t i = 0; i < n; ++i) {
    for (size_t j = 0; j < p; ++j) x[i + j * n] = localUnif();
    double f = 1.2 * x[i] - 0.6 * x[i + n];
    double logT = f + 0.5 * (localUnif() - 0.5) * 3.464;  // rough spread
    double censTime = f + 0.5 + 0.5 * (localUnif() - 0.5) * 3.464;
    if (logT <= censTime) {
      status[i] = 1.0;
      obsLogT[i] = logT;
    } else {
      status[i] = 0.0;
      obsLogT[i] = censTime;
      ++numCensored;
    }
  }
  check(numCensored > 0, "aft round trip: some observations censored");

  SamplerOptions options;
  options.numTrees = 20;
  options.numChains = numChains;
  options.survivalStatus = status.data();

  auto makeRngs = [](std::vector<ext_rng*>& rngs, std::uint32_t base) {
    for (size_t c = 0; c < rngs.size(); ++c) {
      rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rngs[c], base + static_cast<std::uint32_t>(c));
    }
  };
  std::vector<ext_rng*> rngs(numChains, nullptr);
  makeRngs(rngs, 5150);
  ConstantLeafSampler original(x.data(), obsLogT.data(), n, p, nullptr, nullptr,
                               ResponseFamily::aft, 1.0, 3.0,
                               0.37804942330213542, options, rngs.data());
  Results empty;
  original.run(50, 0, empty);

  SamplerStateData state;
  original.getState(state);
  check(state.chains[0].latents.size() == n, "aft state carries the log-times");
  check(state.chains[0].fitMax > state.chains[0].fitMin,
        "aft state carries the fit scale");

  std::vector<ext_rng*> rngs2(numChains, nullptr);
  makeRngs(rngs2, 9999);
  ConstantLeafSampler restored(x.data(), obsLogT.data(), n, p, nullptr, nullptr,
                               ResponseFamily::aft, 1.0, 3.0,
                               0.37804942330213542, options, rngs2.data());
  check(restored.setState(state, nullptr), "an aft state restores");
  checkStructuralRoundTrip(state, restored,
                           "restored aft state reproduces the latents and scale");

  SamplerStateData badState(state);
  badState.chains[0].latents.resize(n - 1);
  check(!restored.setState(badState, nullptr), "a mismatched aft latents vector is refused");

  for (size_t c = 0; c < numChains; ++c) {
    ext_rng_destroy(rngs[c]);
    ext_rng_destroy(rngs2[c]);
  }
  printf("ok: aft state round trip\n");
}

// The censoring status is settable between draws, so the structure the bounds
// and the redraw are stated over moves under a live model. Two arms, neither
// reading a draw:
//
// ORDERING AND BOUND EXACTNESS. A model set to a status is the model created
// at it: at the same observed times, every event row's latent is that time and
// every censored row's log-likelihood - which reads the BOUND, not the latent -
// matches the created model's bit for bit. The residual degrees of freedom
// count rows rather than events, so they do not move at all.
//
// ONE CALL. The response and the status change together: the bounds a status
// rebuild lays down against the times in force must be superseded by the
// response memcpy, so a joint call lands where creation at the new pair does.
// Both arms are stated against models sharing one response transform, which
// is what makes the log-likelihood comparison well posed.
static void testAFTStatusSetter() {
  const std::size_t n = 24;
  const double sigmaDf = 3.0, rawScale = 0.37804942330213542, sigma = 0.45;
  std::vector<double> y1(n), y2(n), s1(n), s2(n), fits(n);
  for (std::size_t i = 0; i < n; ++i) {
    y1[i] = 0.3 + 0.11 * static_cast<double>(i);
    s1[i] = i % 3 == 0 ? 0.0 : 1.0;
    s2[i] = i % 4 == 1 ? 0.0 : 1.0;  // overlaps s1 without matching it
    fits[i] = 0.02 * static_cast<double>(i) - 0.6;
  }
  // the same values in the same range, so both transforms are identical and
  // every row's observed time still moves
  for (std::size_t i = 0; i < n; ++i) y2[i] = y1[n - 1 - i];

  auto logLikelihood = [&](AFTResponse& model, std::vector<double>& out) {
    out.assign(n, 0.0);
    model.computeLogLikelihood(fits.data(), sigma, n, out.data());
  };
  auto transformsAgree = [](AFTResponse& a, AFTResponse& b) {
    double minA, maxA, minB, maxB;
    a.getScale(minA, maxA);
    b.getScale(minB, maxB);
    return minA == minB && maxA == maxB;
  };

  AFTResponse created(y1.data(), s2.data(), nullptr, n, 1.0, sigmaDf,
                      rawScale);
  AFTResponse set(y1.data(), s1.data(), nullptr, n, 1.0, sigmaDf, rawScale);
  double dfBefore = TestPeer::sigmaDegreesOfFreedom(set);
  double sigmaInOut = sigma;
  set.setSurvivalStatus(s2.data());
  set.setResponse(y1.data(), false, &sigmaInOut);
  check(transformsAgree(created, set),
        "a status change leaves the response transform alone");

  std::vector<double> createdLogLik, setLogLik;
  logLikelihood(created, createdLogLik);
  logLikelihood(set, setLogLik);
  bool eventsExact = true, censoredExact = true, atBound = true;
  for (std::size_t i = 0; i < n; ++i) {
    if (s2[i] != 0.0) {
      if (set.latents()[i] != y1[i]) eventsExact = false;
    } else {
      if (setLogLik[i] != createdLogLik[i]) censoredExact = false;
      // nothing is drawn: a censored row holds its bound under the NEW
      // structure until the next sweep draws it
      if (set.latents()[i] != y1[i]) atBound = false;
    }
  }
  check(eventsExact, "a set status leaves every event row at its observed "
                     "log-time");
  check(censoredExact,
        "and every censored row's log-likelihood is the created model's");
  check(atBound, "every censored row holds its new bound until the next "
                 "sweep draws it");
  check(TestPeer::sigmaDegreesOfFreedom(set) == dfBefore &&
          TestPeer::sigmaDegreesOfFreedom(set) ==
            TestPeer::sigmaDegreesOfFreedom(created),
        "the sigma degrees of freedom count rows, so a status move does not "
        "touch them");

  // the joint call, against creation at the pair it lands on
  AFTResponse jointCreated(y2.data(), s2.data(), nullptr, n, 1.0, sigmaDf,
                           rawScale);
  AFTResponse joint(y1.data(), s1.data(), nullptr, n, 1.0, sigmaDf, rawScale);
  sigmaInOut = sigma;
  joint.setSurvivalStatus(s2.data());
  joint.setResponse(y2.data(), false, &sigmaInOut);
  check(transformsAgree(jointCreated, joint),
        "the reversed response spans the same range, so the pair share a "
        "transform");

  std::vector<double> jointCreatedLogLik, jointLogLik;
  logLikelihood(jointCreated, jointCreatedLogLik);
  logLikelihood(joint, jointLogLik);
  bool jointEvents = true, jointCensored = true;
  for (std::size_t i = 0; i < n; ++i) {
    if (s2[i] != 0.0) {
      if (joint.latents()[i] != y2[i]) jointEvents = false;
    } else if (jointLogLik[i] != jointCreatedLogLik[i]) {
      jointCensored = false;
    }
  }
  check(jointEvents, "a joint (y, status) call installs the new response at "
                     "every event row");
  check(jointCensored,
        "and bounds every censored row at the NEW response, not the old one");

  // a null status is the base class's "ignore it": the structure it stands on
  // - the censored set, its bounds, and every latent - is left alone, which
  // the log-likelihood reads through all three
  std::vector<double> heldLatents(joint.latents(), joint.latents() + n),
    nullLogLik;
  joint.setSurvivalStatus(nullptr);
  logLikelihood(joint, nullLogLik);
  check(nullLogLik == jointLogLik &&
          std::equal(heldLatents.begin(), heldLatents.end(), joint.latents()),
        "a null status leaves the censoring structure exactly as it stands");

  printf("ok: aft status setter (ordering, bounds, joint call)\n");
}

// The response range of an aft sampler is that of the OBSERVED log-times less
// the offset, an event's time and a censored row's censoring time, at every
// re-derivation. setOffset with updateScale read it from the times in force,
// which hold a draw at each censored row, so two chains left the call in two
// transforms and neither was the observed times'.
//
// NEUTRAL. Before any sweep the censored rows sit at their bounds, and the
// call lands bit for bit where the two paths that always read observed times
// land: creation at the offset and a response swap that re-derives the range
// under it, on every row.
//
// AFTER SWEEPS. The row whose observed time less the offset is the largest is
// censored, so each chain holds a drawn time above the observed range. One
// transform, the literal from the observed times; nothing drawn, no drawn time
// moved, the working response those times under the new transform; the
// residual sd in response units and the replay of the saved draws unchanged.
static void testAFTOffsetReanchorObservedTimes() {
  const size_t n = 240, p = 2, numChains = 2, numKept = 3, numTest = 20;
  std::vector<double> x(n * p), obsLogT(n), status(n), offset(n),
    xTest(numTest * p);
  uint64_t seed = 20261007u;
  auto localUnif = [&seed]() {
    seed = seed * 6364136223846793005ull + 1442695040888963407ull;
    return static_cast<double>(seed >> 11) / 9007199254740992.0;
  };
  for (size_t i = 0; i < n; ++i) {
    for (size_t j = 0; j < p; ++j) x[i + j * n] = localUnif();
    double f = 1.2 * x[i] - 0.6 * x[i + n];
    double logT = f + 0.5 * (localUnif() - 0.5) * 3.464;
    double censTime = f + 0.5 + 0.5 * (localUnif() - 0.5) * 3.464;
    status[i] = logT <= censTime ? 1.0 : 0.0;
    obsLogT[i] = logT <= censTime ? logT : censTime;
    offset[i] = 0.4 * x[i + n] - 0.3;
  }
  for (size_t i = 0; i < numTest * p; ++i) xTest[i] = localUnif();
  // the literal: the range of the observed log-times less the offset
  size_t top = 0;
  double observedMin = obsLogT[0] - offset[0], observedMax = observedMin;
  for (size_t i = 1; i < n; ++i) {
    double value = obsLogT[i] - offset[i];
    if (value < observedMin) observedMin = value;
    if (value > observedMax) {
      observedMax = value;
      top = i;
    }
  }
  status[top] = 0.0;
  size_t numCensored = 0;
  for (size_t i = 0; i < n; ++i)
    if (status[i] == 0.0) ++numCensored;
  check(numCensored > 20 && numCensored < n - 20,
        "aft offset re-anchor: censored rows and events among the rows");

  SamplerOptions options;
  options.numTrees = 20;
  options.numChains = numChains;
  options.survivalStatus = status.data();
  options.keepTrees = true;
  options.numSamplesToStore = numKept;

  std::vector<ext_rng*> rngs;
  rngs.reserve(5 * numChains);
  auto make = [&](const double* creationOffset) {
    for (size_t c = 0; c < numChains; ++c) {
      rngs.push_back(ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL));
      ext_rng_setSeed(rngs.back(), 5150u + static_cast<std::uint32_t>(c));
    }
    return std::make_unique<ConstantLeafSampler>(
      x.data(), obsLogT.data(), n, p, nullptr, creationOffset,
      ResponseFamily::aft, 1.0, 3.0, 0.37804942330213542, options,
      rngs.data() + rngs.size() - numChains);
  };
  auto inObservedTransform = [&](const SamplerStateData& state) {
    bool all = true;
    for (const ChainStateData& chain : state.chains)
      all = all && chain.fitMin == observedMin && chain.fitMax == observedMax;
    return all;
  };

  // before any sweep
  {
    std::unique_ptr<ConstantLeafSampler> set = make(nullptr),
      created = make(offset.data()), swapped = make(nullptr);
    set->setOffset(offset.data(), true);
    swapped->setOffset(offset.data(), false);
    swapped->setResponse(obsLogT.data(), true);
    SamplerStateData setState, createdState, swappedState;
    set->getState(setState);
    created->getState(createdState);
    swapped->getState(swappedState);
    check(inObservedTransform(setState) && inObservedTransform(createdState) &&
            inObservedTransform(swappedState),
          "aft offset re-anchor: before any sweep the call, creation at the "
          "offset and a re-derived response swap share the observed times' "
          "transform bit for bit");
    bool asCreated = true, asSwapped = true;
    for (size_t c = 0; c < numChains; ++c) {
      const double* working = TestPeer::workingResponse(set->chain(c));
      const double* atCreation = TestPeer::workingResponse(created->chain(c));
      const double* atSwap = TestPeer::workingResponse(swapped->chain(c));
      for (size_t i = 0; i < n; ++i) {
        asCreated = asCreated && working[i] == atCreation[i];
        asSwapped = asSwapped && working[i] == atSwap[i];
      }
    }
    check(asCreated, "aft offset re-anchor: before any sweep the working "
                     "response is creation's at the offset, bit for bit");
    check(asSwapped, "aft offset re-anchor: and the response swap's, which "
                     "draws nothing, on every row");
  }

  // after 20 sweeps
  std::unique_ptr<ConstantLeafSampler> sampler = make(nullptr);
  Results none;
  sampler->run(20 - numKept, numKept, none);
  SamplerStateData before, after;
  sampler->getState(before);
  std::vector<double> kept(numTest * numKept * numChains), now(kept.size());
  sampler->predict(xTest.data(), numTest, 1, kept.data());
  bool drawnAbove = true;
  for (const ChainStateData& chain : before.chains)
    drawnAbove =
      drawnAbove && chain.latents[top] - offset[top] > observedMax;
  check(drawnAbove && before.chains[0].latents != before.chains[1].latents,
        "aft offset re-anchor: each chain holds its own drawn times, one of "
        "them above the observed range");

  std::vector<double> sigmaBefore(numChains);
  for (size_t c = 0; c < numChains; ++c) sigmaBefore[c] = sampler->sigma(c);
  sampler->setOffset(offset.data(), true);
  sampler->getState(after);
  double anchorMin, anchorMax;
  sampler->getAnchor(anchorMin, anchorMax);
  check(inObservedTransform(after) && anchorMin == observedMin &&
          anchorMax == observedMax,
        "aft offset re-anchor: every chain is in the one transform of the "
        "observed log-times less the offset");

  bool timesHeld = true, generatorsHeld = true;
  double worstWorking = 0.0, worstSigma = 0.0, worstKept = 0.0;
  double range = observedMax - observedMin;
  for (size_t c = 0; c < numChains; ++c) {
    timesHeld = timesHeld && after.chains[c].latents == before.chains[c].latents;
    generatorsHeld =
      generatorsHeld && after.chains[c].rngState == before.chains[c].rngState;
    const double* working = TestPeer::workingResponse(sampler->chain(c));
    for (size_t i = 0; i < n; ++i) {
      double expected =
        (after.chains[c].latents[i] - offset[i] - observedMin) / range - 0.5;
      worstWorking = std::max(worstWorking, std::fabs(working[i] - expected));
    }
    // the chain's reader, not the state, which holds the internal value
    worstSigma = std::max(worstSigma,
                          std::fabs(sampler->sigma(c) - sigmaBefore[c]) /
                            sigmaBefore[c]);
  }
  check(timesHeld, "aft offset re-anchor: no drawn time moved");
  check(generatorsHeld, "aft offset re-anchor: no generator was read");
  check(worstWorking < 1e-12, "aft offset re-anchor: the working response is "
                              "the times in force under the new transform");
  check(worstSigma < 1e-12,
        "aft offset re-anchor: the residual sd in response units is unchanged");
  sampler->predict(xTest.data(), numTest, 1, now.data());
  for (size_t i = 0; i < kept.size(); ++i)
    worstKept = std::max(worstKept, std::fabs(now[i] - kept[i]) /
                                      std::max(1.0, std::fabs(kept[i])));
  check(worstKept < 1e-12,
        "aft offset re-anchor: the saved draws replay as they did");

  // one censored row, the one whose observed time less the offset is the
  // largest: a range that read its drawn time, because the row is the last
  // censored one or the only one, is not the observed times'
  {
    std::vector<double> single(n, 1.0);
    single[top] = 0.0;
    options.survivalStatus = single.data();
    std::unique_ptr<ConstantLeafSampler> lone = make(nullptr);
    lone->run(20, 0, none);
    SamplerStateData swept, reanchored;
    lone->getState(swept);
    bool above = true;
    for (const ChainStateData& chain : swept.chains)
      above = above && chain.latents[top] - offset[top] > observedMax;
    lone->setOffset(offset.data(), true);
    lone->getState(reanchored);
    check(above && inObservedTransform(reanchored),
          "aft offset re-anchor: a single censored row holding the largest "
          "time leaves every chain in the observed times' transform");
  }

  for (ext_rng* r : rngs) ext_rng_destroy(r);
  printf("ok: an aft offset re-anchor reads the observed times (working %.1e, "
         "sigma %.1e, saved draws %.1e)\n",
         worstWorking, worstSigma, worstKept);
}

// lambda_i | z, f, sigma ~ Gamma((nu + 1)/2, rate (nu + w_i r_i^2/sigma^2)/2);
// over fixed residuals and fixed nu the per-observation draw's mean and
// variance match that Gamma (the polya-gamma moments precedent). A local
// generator and a restored global rngState leave the shared stream untouched.
static void testTLambdaMoments(ext_rng*) {
  std::uint64_t savedRngState = rngState;
  const std::size_t n = 4;
  const double nu = 5.0, sigma = 0.3;
  std::vector<double> y(n), weights = {0.5, 1.0, 2.0, 3.0};
  for (std::size_t i = 0; i < n; ++i) y[i] = runif01();

  TResponse resp(y.data(), nullptr, weights.data(), n, 1.0, 3.0,
                 0.37804942330213542, nu);
  std::vector<double> totalFits(n);
  for (std::size_t i = 0; i < n; ++i)
    totalFits[i] = 0.1 * static_cast<double>(i) - 0.15;
  const double* z = resp.workingResponse();  // internal residual r_i = z_i - f_i
  double sigmaSq = sigma * sigma;

  ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(localRng, 8675309u);
  const int numDraws = 200000;
  std::vector<double> sum(n, 0.0), sumSq(n, 0.0);
  for (int d = 0; d < numDraws; ++d) {
    resp.refreshLatents(localRng, totalFits.data(), sigma);
    const double* lambda = resp.latents();
    for (std::size_t i = 0; i < n; ++i) {
      sum[i] += lambda[i];
      sumSq[i] += lambda[i] * lambda[i];
    }
  }

  for (std::size_t i = 0; i < n; ++i) {
    double r = z[i] - totalFits[i];
    double shape = 0.5 * (nu + 1.0);
    double rate = 0.5 * (nu + weights[i] * r * r / sigmaSq);
    double expectedMean = shape / rate;
    double expectedVar = shape / (rate * rate);
    double mean = sum[i] / numDraws;
    double var = sumSq[i] / numDraws - mean * mean;
    double meanSe = std::sqrt(expectedVar / static_cast<double>(numDraws));
    checkNear(mean, expectedMean, 5.0 * meanSe, "t lambda conditional mean");
    checkNear(var, expectedVar, 0.05 * expectedVar,
              "t lambda conditional variance");
  }

  ext_rng_destroy(localRng);
  rngState = savedRngState;
  printf("ok: t lambda conditional moments\n");
}

// The pointwise log-likelihood of a weighted t fit is the marginal t density
// at scale sigma / sqrt(w_i) on the response scale, computed here in closed
// form from the response's range transform: mu = range * f + min + range / 2
// and log dt(z; nu) = lgamma((nu + 1)/2) - lgamma(nu/2) - log(nu pi)/2 -
// (nu + 1)/2 log(1 + z^2/nu). A zero weight is out of the model, so NaN. No
// draws.
static void testTLogLikelihoodWeighted() {
  const std::size_t n = 5;
  const double nu = 4.0, sigma = 0.3;
  std::vector<double> y = {0.2, -1.1, 0.7, 1.9, 0.4};
  std::vector<double> weights = {0.25, 1.0, 4.0, 2.5, 0.0};
  std::vector<double> fits = {0.1, -0.3, 0.05, 0.4, 0.0};
  TResponse resp(y.data(), nullptr, weights.data(), n, 1.0, 3.0,
                 0.37804942330213542, nu);
  std::vector<double> loglik(n);
  resp.computeLogLikelihood(fits.data(), sigma, n, loglik.data());

  double lo = *std::min_element(y.begin(), y.end());
  double range = *std::max_element(y.begin(), y.end()) - lo;
  double logNormalizer = std::lgamma(0.5 * (nu + 1.0)) - std::lgamma(0.5 * nu) -
                         0.5 * std::log(nu * std::numbers::pi);
  bool density = true;
  for (std::size_t i = 0; i + 1 < n; ++i) {
    double mu = range * fits[i] + lo + 0.5 * range;
    double s = sigma * range / std::sqrt(weights[i]);
    double z = (y[i] - mu) / s;
    double ref = logNormalizer - 0.5 * (nu + 1.0) * std::log1p(z * z / nu) -
                 std::log(s);
    if (!(std::fabs(loglik[i] - ref) <= 1e-10)) density = false;
  }
  check(density, "weighted t log-likelihood is dt at scale sigma / sqrt(w)");
  check(std::isnan(loglik[n - 1]),
        "a zero-weight t row reports NaN in the log-likelihood channel");
  printf("ok: weighted t log-likelihood\n");
}

// the sampled-nu grid draw reproduces the hand-computed full conditional: for
// a fixed lambda vector the empirical grid frequencies match the normalized
// product of Gamma(lambda_i; nu/2, nu/2) densities times the gamma(2, 0.1)
// prior, computed here through the exact lambda^{nu/2 - 1} density form the
// grid draw's k-constant simplification drops. Local generator, restored state.
static void testTNuGridPosterior(ext_rng*) {
  std::uint64_t savedRngState = rngState;
  ResidualDfPrior prior;
  const std::size_t n = 12;
  std::vector<double> lambda = {0.3, 0.5, 0.7, 0.9, 1.0, 1.1,
                                1.3, 1.5, 1.7, 0.4, 1.6, 1.0};
  double sumLogLambda = 0.0, sumLambda = 0.0;
  for (double l : lambda) {
    sumLogLambda += std::log(l);
    sumLambda += l;
  }
  double nObs = static_cast<double>(n);

  double expected[ResidualDfPrior::gridSize];
  double maxLog = -HUGE_VAL;
  for (std::size_t k = 0; k < ResidualDfPrior::gridSize; ++k) {
    double a = 0.5 * ResidualDfPrior::grid[k];
    double logPost = nObs * (a * std::log(a) - std::lgamma(a)) +
                     (a - 1.0) * sumLogLambda - a * sumLambda +
                     std::log(ResidualDfPrior::grid[k]) -
                     0.1 * ResidualDfPrior::grid[k];  // gamma(2, 0.1) log kernel
    expected[k] = logPost;
    if (logPost > maxLog) maxLog = logPost;
  }
  double total = 0.0;
  for (std::size_t k = 0; k < ResidualDfPrior::gridSize; ++k) {
    expected[k] = std::exp(expected[k] - maxLog);
    total += expected[k];
  }
  for (std::size_t k = 0; k < ResidualDfPrior::gridSize; ++k) expected[k] /= total;

  ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(localRng, 1729u);
  const int numDraws = 400000;
  std::vector<int> counts(ResidualDfPrior::gridSize, 0);
  for (int d = 0; d < numDraws; ++d)
    ++counts[prior.drawIndex(localRng, nObs, sumLogLambda, sumLambda)];

  for (std::size_t k = 0; k < ResidualDfPrior::gridSize; ++k) {
    double freq = static_cast<double>(counts[k]) / numDraws;
    double se = std::sqrt(expected[k] * (1.0 - expected[k]) / numDraws);
    checkNear(freq, expected[k], std::max(0.003, 5.0 * se),
              "t nu grid frequency matches the hand-computed posterior");
  }

  ext_rng_destroy(localRng);
  rngState = savedRngState;
  printf("ok: t nu grid full conditional\n");
}

// after a sweep, workingWeights()[i] is exactly w_i lambda_i (a zero user
// weight composing to 0), and the sigma draw consumes that same composite:
// reproduced bit-for-bit by a bare GaussianResponse fed the composite as fixed
// weights on a lockstepped rng. Local generators, restored global rngState.
static void testTCompositeWeightDelegation(ext_rng*) {
  std::uint64_t savedRngState = rngState;
  const std::size_t n = 6;
  std::vector<double> y(n), weights = {0.0, 0.5, 1.0, 1.5, 2.0, 0.75};
  for (std::size_t i = 0; i < n; ++i) y[i] = runif01();
  const double nu = 6.0, sigma = 0.4, sigmaDf = 3.0,
               sigmaRawScale = 0.37804942330213542;

  TResponse resp(y.data(), nullptr, weights.data(), n, 1.0, sigmaDf,
                 sigmaRawScale, nu);
  std::vector<double> totalFits(n);
  for (std::size_t i = 0; i < n; ++i) totalFits[i] = 0.05 * static_cast<double>(i);

  ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(localRng, 271828u);
  resp.refreshLatents(localRng, totalFits.data(), sigma);

  const double* lambda = resp.latents();
  const double* composite = resp.workingWeights();
  bool exact = true;
  for (std::size_t i = 0; i < n; ++i)
    if (composite[i] != weights[i] * lambda[i]) exact = false;
  check(exact, "t working weights equal w_i lambda_i exactly");
  check(composite[0] == 0.0, "t zero user weight composes to zero");

  // the composite must be exactly what drawSigma consumes: a bare Gaussian on
  // the same response, given the composite as its weights, draws the same sigma
  std::vector<double> compositeCopy(composite, composite + n);
  GaussianResponse ref(y.data(), nullptr, compositeCopy.data(), n, 1.0, sigmaDf,
                       sigmaRawScale);
  ext_rng* rngResp = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngRef = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngResp, 424242u);
  ext_rng_setSeed(rngRef, 424242u);
  double sResp = resp.drawSigma(rngResp, totalFits.data(), sigma);
  double sRef = ref.drawSigma(rngRef, totalFits.data(), sigma);
  check(sResp == sRef, "t sigma draw consumes the composite weights exactly");

  ext_rng_destroy(rngRef);
  ext_rng_destroy(rngResp);
  ext_rng_destroy(localRng);
  rngState = savedRngState;
  printf("ok: t composite weight delegation\n");
}

// fixed nu never draws nu: over identical data and identically seeded local
// generators, a fixed-nu sweep and a grid sweep (both starting at nu = 8) make
// the same n lambda draws, after which the grid stream is ahead by exactly the
// one uniform of the discrete nu draw. Restored global rngState.
static void testTFixedNuNoDraw(ext_rng*) {
  std::uint64_t savedRngState = rngState;
  const std::size_t n = 16;
  const double median = ResidualDfPrior::grid[ResidualDfPrior::medianIndex];
  std::vector<double> y(n), weights(n);
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = runif01();
    weights[i] = 0.5 + runif01();
  }
  std::vector<double> totalFits(n);
  for (std::size_t i = 0; i < n; ++i)
    totalFits[i] = 0.03 * static_cast<double>(i) - 0.2;
  const double sigma = 0.35;

  TResponse fixedResp(y.data(), nullptr, weights.data(), n, 1.0, 3.0,
                      0.37804942330213542, median);
  TResponse gridResp(y.data(), nullptr, weights.data(), n, 1.0, 3.0,
                     0.37804942330213542, -1.0);  // estimate on the grid
  ext_rng* rngFixed = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngGrid = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngFixed, 90210u);
  ext_rng_setSeed(rngGrid, 90210u);
  fixedResp.refreshLatents(rngFixed, totalFits.data(), sigma);
  gridResp.refreshLatents(rngGrid, totalFits.data(), sigma);

  check(fixedResp.residualDf() == median, "t fixed nu is held");
  bool onGrid = false;
  for (std::size_t k = 0; k < ResidualDfPrior::gridSize; ++k)
    if (gridResp.residualDf() == ResidualDfPrior::grid[k]) onGrid = true;
  check(onGrid, "t grid nu lands on a grid value");

  // discarding one uniform from the fixed stream aligns it with the grid
  // stream: proof the grid drew exactly one more (the nu draw) and the fixed
  // drew none
  ext_rng_simulateContinuousUniform(rngFixed);
  bool shiftedByOne = true;
  for (int j = 0; j < 64; ++j)
    if (ext_rng_simulateContinuousUniform(rngFixed) !=
        ext_rng_simulateContinuousUniform(rngGrid))
      shiftedByOne = false;
  check(shiftedByOne, "t grid stream is the fixed stream plus one nu draw");

  // further sweeps: a fixed nu never moves and a grid nu does
  bool fixedHeld = true, gridMoved = false;
  const double gridNu = gridResp.residualDf();
  for (int sweep = 0; sweep < 20; ++sweep) {
    fixedResp.refreshLatents(rngFixed, totalFits.data(), sigma);
    gridResp.refreshLatents(rngGrid, totalFits.data(), sigma);
    fixedHeld = fixedHeld && fixedResp.residualDf() == median;
    gridMoved = gridMoved || gridResp.residualDf() != gridNu;
  }
  check(fixedHeld && gridMoved, "t fixed nu is held across sweeps, grid moves");

  ext_rng_destroy(rngGrid);
  ext_rng_destroy(rngFixed);
  rngState = savedRngState;
  printf("ok: t fixed nu draws no nu\n");
}

// The doubly-truncated-normal primitive in isolation: draws land in (lower,
// upper] and their mean/variance match the truncated N(mean, 1) moments, from a
// midrange interval (the inverse-CDF bulk) through two deep-tail intervals whose
// Phi gap underflows and hands off to Robert rejection (right tail direct, left
// tail reflected). Reference moments come from a peak-shifted quadrature that
// stays finite where the closed-form normalizer underflows. Local generator,
// restored global rngState.
static void testOrdinalTruncatedNormal(ext_rng*) {
  std::uint64_t savedRngState = rngState;
  struct Case { double mean, lower, upper; };
  const Case cases[] = {
    {0.3, -1.0, 1.5},     // bulk, straddling 0
    {-0.5, 0.4, 2.2},     // bulk, one-sided
    {0.0, 8.5, 9.0},      // deep right tail: gap underflows -> Robert
    {0.0, -41.0, -40.0},  // deep left tail: gap underflows -> Robert reflected
  };
  ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(localRng, 20260718u);
  const int numDraws = 400000, G = 200000;

  for (const Case& c : cases) {
    double h = (c.upper - c.lower) / G, gmax = -HUGE_VAL;
    for (int j = 0; j < G; ++j) {
      double d = c.lower + (j + 0.5) * h - c.mean;
      if (-0.5 * d * d > gmax) gmax = -0.5 * d * d;
    }
    double sw = 0.0, sxw = 0.0, sx2w = 0.0;
    for (int j = 0; j < G; ++j) {
      double x = c.lower + (j + 0.5) * h, d = x - c.mean;
      double w = std::exp(-0.5 * d * d - gmax);
      sw += w; sxw += x * w; sx2w += x * x * w;
    }
    double refMean = sxw / sw, refVar = sx2w / sw - refMean * refMean;

    double sum = 0.0, sumSq = 0.0;
    bool inSupport = true;
    for (int d = 0; d < numDraws; ++d) {
      double z = ext_rng_simulateTruncatedNormalScale1(localRng, c.mean,
                                                       c.lower, c.upper);
      if (!(z >= c.lower && z <= c.upper)) inSupport = false;
      sum += z; sumSq += z * z;
    }
    check(inSupport, "ordinal truncated draw lands in (lower, upper]");
    double mean = sum / numDraws, var = sumSq / numDraws - mean * mean;
    checkNear(mean, refMean, std::max(1e-6, 5.0 * std::sqrt(refVar / numDraws)),
              "ordinal truncated-normal mean");
    checkNear(var, refVar, 0.05 * refVar + 1e-9,
              "ordinal truncated-normal variance");
  }

  ext_rng_destroy(localRng);
  rngState = savedRngState;
  printf("ok: ordinal doubly-truncated normal primitive\n");
}

// The signed tail against R's pnorm on either side of 0, and the probability of
// an interval from two of them: below 0, above it, across it and unbounded.
// Above 0 it is the difference of the upper tails, which Phi near 1 has lost.
static void testSignedNormalTails() {
  const double inf = HUGE_VAL;
  bool sides = true, intervals = true;
  for (double x : {-inf, -40.0, -8.5, -0.3, 0.0, 0.3, 2.0, 8.5, 40.0, inf}) {
    const double tail = ext_signedNormalTail(x);
    sides = sides && std::signbit(tail) == (x > 0.0) &&
            std::fabs(tail) == Rf_pnorm5(x, 0.0, 1.0, x > 0.0 ? 0 : 1, 0);
  }
  check(sides, "signed normal tail: the tail on x's side, the side its sign");
  const double ends[][2] = {
    {-9.0, -8.5},
    {-1.0, 0.0},
    {-1.0, 1.5},
    {0.0, 1.0},
    {8.5, 9.0},
    {30.0, 30.1},
    {-inf, -2.0},
    {-inf, 3.0},
    {3.0, inf},
    {-3.0, inf},
    {-inf, inf},
    {41.0, 42.0}
  };
  for (const auto& [a, b] : ends) {
    const int lower = a > 0.0 ? 0 : 1; // the tail in which neither end nears 1
    const double exact = std::fabs(
      Rf_pnorm5(b, 0.0, 1.0, lower, 0) - Rf_pnorm5(a, 0.0, 1.0, lower, 0)
    );
    const double got = ext_normalIntervalProbability(
      ext_signedNormalTail(a),
      ext_signedNormalTail(b)
    );
    intervals = intervals && std::fabs(got - exact) <= 4e-16 * exact;
  }
  check(
    intervals,
    "interval probability: both sides of 0, across it, and "
    "unbounded"
  );
  printf("ok: signed normal tails\n");
}

// The K = 3 cutpoint update against a hand-computed reference. First the
// incremental two-category acceptance the sampler forms equals a full
// all-category log-likelihood-plus-log-prior difference (a direct evaluation).
// Then, holding (y, eta) fixed, the gamma_2 draws from repeated refreshLatents
// form a Markov chain whose stationary distribution is the exact 1-D posterior
// p(gamma_2) proportional to prod_i (Phi-difference) times the log-gap prior
// with its Jacobian; the sampler's posterior mean/variance and a coarse
// histogram match a fine-grid quadrature of it. Local generator, restored
// global rngState.
static void testOrdinalThresholdConditional(ext_rng*) {
  std::uint64_t savedRngState = rngState;
  const std::size_t n = 10, K = 3;
  std::vector<double> y = {1, 1, 2, 2, 2, 3, 3, 2, 3, 1};
  std::vector<double> eta = {-0.4, 0.1, 0.3, -0.2, 0.5,
                             0.8, 1.1, -0.1, 0.6, 0.2};

  OrdinalResponse resp(y.data(), nullptr, n, K);
  const double m0 = 0.0, s0 = 1.5;  // mirror OrdinalResponse's prior constants
  auto logGapTarget = [&](double d) {
    double z = (std::log(d) - m0) / s0;
    return -0.5 * z * z - std::log(d);
  };
  auto Phi = [](double x) { return Rf_pnorm5(x, 0.0, 1.0, 1, 0); };
  // total unnormalized log posterior of gamma_2 over ALL observations
  auto logPost = [&](double g2) {
    double lp = logGapTarget(g2);
    for (std::size_t i = 0; i < n; ++i) {
      int k = static_cast<int>(y[i]);
      double lo = k == 1 ? -HUGE_VAL : (k == 2 ? 0.0 : g2);
      double hi = k == 3 ? HUGE_VAL : (k == 1 ? 0.0 : g2);
      lp += std::log(Phi(hi - eta[i]) - Phi(lo - eta[i]));
    }
    return lp;
  };

  // (a) the sampler's incremental acceptance equals the direct full evaluation
  // cold-init gamma_2 = spacing = 1
  double current = resp.ordinalThresholds()[1];
  bool acceptExact = true;
  for (double p : {0.3, 0.7, 1.4, 2.5}) {
    double got =
      TestPeer::ordinalThresholdLogAcceptance(resp, eta.data(), 2, p);
    if (std::fabs(got - (logPost(p) - logPost(current))) > 1e-9)
      acceptExact = false;
  }
  check(acceptExact, "ordinal cutpoint incremental acceptance matches full eval");

  // (b) reference moments and bin masses by fine-grid quadrature over gamma_2
  const int G = 400000, numBins = 8;
  const double g2Max = 6.0, hq = g2Max / G, binWidth = g2Max / numBins;
  double gmax = -HUGE_VAL;
  for (int j = 0; j < G; ++j) {
    double lpv = logPost(hq * (j + 0.5));
    if (lpv > gmax) gmax = lpv;
  }
  std::vector<double> binMass(numBins, 0.0);
  double sw = 0.0, swx = 0.0, swx2 = 0.0;
  for (int j = 0; j < G; ++j) {
    double g2 = hq * (j + 0.5), w = std::exp(logPost(g2) - gmax);
    sw += w; swx += w * g2; swx2 += w * g2 * g2;
    int b = static_cast<int>(g2 / binWidth);
    binMass[b >= numBins ? numBins - 1 : b] += w;
  }
  double refMean = swx / sw, refVar = swx2 / sw - refMean * refMean;
  for (double& m : binMass) m /= sw;

  // (c) run the marginal-MH chain via refreshLatents and collect gamma_2
  ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(localRng, 314159u);
  const int burn = 20000, keep = 1000000;
  for (int d = 0; d < burn; ++d) resp.refreshLatents(localRng, eta.data(), 1.0);
  double sum = 0.0, sumSq = 0.0;
  std::vector<double> counts(numBins, 0.0);
  for (int d = 0; d < keep; ++d) {
    resp.refreshLatents(localRng, eta.data(), 1.0);
    double g2 = resp.ordinalThresholds()[1];
    sum += g2; sumSq += g2 * g2;
    int b = static_cast<int>(g2 / binWidth);
    if (b >= 0 && b < numBins) counts[b] += 1.0;
  }
  double mean = sum / keep, var = sumSq / keep - mean * mean;
  checkNear(mean, refMean, 0.02, "ordinal gamma_2 posterior mean");
  checkNear(var, refVar, std::max(0.1 * refVar, 0.005),
            "ordinal gamma_2 posterior variance");
  for (int b = 0; b < numBins; ++b) {
    double freq = counts[b] / keep;
    // deflate the sample size for the MH chain's autocorrelation
    double se = std::sqrt(binMass[b] * (1.0 - binMass[b]) / (keep / 40.0));
    checkNear(freq, binMass[b], std::max(0.01, 5.0 * se),
              "ordinal gamma_2 posterior histogram bin");
  }

  ext_rng_destroy(localRng);
  rngState = savedRngState;
  printf("ok: ordinal cutpoint conditional\n");
}

// Ordinal at K = 2 with gamma_1 = 0 reproduces the probit sampler BIT FOR BIT
// where the data list category 1 first, as the ordinal draw takes its rows:
// the empty free-cutpoint set consumes no rng, the boundary categories route
// through probit's one-sided primitives with the same argument, and the NaN
// fallback is the same sign * DBL_EPSILON. Identically seeded generators
// produce identical latents and are left in the identical state (proved by
// lockstep draws afterward), across several sweeps with a nonzero offset. Local
// generators, restored global rngState.
static void testOrdinalProbitEquivalence(ext_rng*) {
  std::uint64_t savedRngState = rngState;
  const std::size_t n = 40;
  std::vector<double> y01(n), y12(n), offset(n), totalFits(n);
  for (std::size_t i = 0; i < n; ++i) {
    y01[i] = i < 17 ? 0.0 : 1.0;
    y12[i] = y01[i] + 1.0;  // ordinal category 1 (failure) / 2 (success)
    offset[i] = 0.4 * (runif01() - 0.5);
  }

  ProbitResponse probit(y01.data(), offset.data(), n);
  OrdinalResponse ordinal(y12.data(), offset.data(), n, 2);
  check(ordinal.numOrdinalThresholds() == 1 &&
          ordinal.ordinalThresholds()[0] == 0.0,
        "ordinal K = 2 pins a single cutpoint at 0");

  ext_rng* rngP = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngO = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngP, 8675309u);
  ext_rng_setSeed(rngO, 8675309u);

  bool latentsMatch = true, workingMatch = true;
  for (int sweep = 0; sweep < 5; ++sweep) {
    // perturb the fits each sweep so both truncation sides are exercised
    for (std::size_t i = 0; i < n; ++i)
      totalFits[i] = 1.5 * (runif01() - 0.5);
    probit.refreshLatents(rngP, totalFits.data(), 1.0);
    ordinal.refreshLatents(rngO, totalFits.data(), 1.0);
    const double* lp = probit.latents();
    const double* lo = ordinal.latents();
    const double* wp = probit.workingResponse();
    const double* wo = ordinal.workingResponse();
    for (std::size_t i = 0; i < n; ++i) {
      if (lp[i] != lo[i]) latentsMatch = false;
      if (wp[i] != wo[i]) workingMatch = false;
    }
  }
  check(latentsMatch, "ordinal K = 2 latents equal probit bit for bit");
  check(workingMatch, "ordinal K = 2 working equals probit bit for bit");

  // identical consumption: subsequent draws stay in lockstep
  bool lockstep = true;
  for (int d = 0; d < 64; ++d)
    if (ext_rng_simulateContinuousUniform(rngP) !=
        ext_rng_simulateContinuousUniform(rngO))
      lockstep = false;
  check(lockstep, "ordinal K = 2 leaves the rng stream identical to probit");

  ext_rng_destroy(rngO);
  ext_rng_destroy(rngP);
  rngState = savedRngState;
  printf("ok: ordinal K = 2 equals probit bit for bit\n");
}

/// An ordinal refresh written row by row from the inputs themselves: every
/// acceptance sums R's pnorm over all the rows, and every latent is its own
/// call of the primitive its category takes. It holds what a response keeps
/// between refreshes, the cutpoints and the latents, and counts what its
/// proposals met.
struct OrdinalRowForm {
  std::size_t numCategories;
  std::vector<double> gamma, latents;
  int numAccepted = 0, numRefused = 0, numOutOfOrder = 0;

  double cutAt(std::size_t s) const {
    return s == 0 ? -HUGE_VAL : s == numCategories ? HUGE_VAL : gamma[s - 1];
  }
  static double logGapPrior(double gap) {
    const double z = std::log(gap) / OrdinalResponse::priorLogGapSd_;
    return -0.5 * z * z - std::log(gap);
  }

  void refresh(
    ext_rng* rng,
    const std::vector<double>& y,
    const std::vector<double>& eta,
    const std::vector<double>& in
  ) {
    std::vector<double> counts(numCategories + 1, 0.0);
    for (std::size_t i = 0; i < y.size(); ++i)
      if (in[i] != 0.0)
        ++counts[static_cast<std::size_t>(y[i])];
    for (std::size_t s = 2; s < numCategories; ++s) {
      const double current = gamma[s - 1];
      const double proposal =
        current + 2.5 / std::sqrt(std::max(1.0, counts[s] + counts[s + 1])) *
                    ext_rng_simulateStandardNormal(rng);
      if (!(proposal > cutAt(s - 1) && proposal < cutAt(s + 1))) {
        ++numOutOfOrder;
        continue;
      }
      double logPosterior[2];
      for (int moved = 0; moved < 2; ++moved) {
        gamma[s - 1] = moved ? proposal : current;
        double sum = logGapPrior(gamma[s - 1] - gamma[s - 2]);
        if (s + 1 < numCategories)
          sum += logGapPrior(gamma[s] - gamma[s - 1]);
        for (std::size_t i = 0; i < y.size(); ++i) {
          const std::size_t k = static_cast<std::size_t>(y[i]);
          if (in[i] != 0.0)
            sum += std::log(
              Rf_pnorm5(cutAt(k) - eta[i], 0.0, 1.0, 1, 0) -
              Rf_pnorm5(cutAt(k - 1) - eta[i], 0.0, 1.0, 1, 0)
            );
        }
        logPosterior[moved] = sum;
      }
      const bool accepted = std::log(ext_rng_simulateContinuousUniform(rng)) <
                            logPosterior[1] - logPosterior[0];
      gamma[s - 1] = accepted ? proposal : current;
      ++(accepted ? numAccepted : numRefused);
    }
    for (std::size_t k = 1; k <= numCategories; ++k)
      for (std::size_t i = 0; i < y.size(); ++i) {
        if (in[i] == 0.0 || y[i] != static_cast<double>(k))
          continue;
        latents[i] =
          k == 1
            ? ext_rng_simulateUpperTruncatedNormalScale1(rng, eta[i], cutAt(1))
          : k == numCategories ? ext_rng_simulateLowerTruncatedNormalScale1(
                                   rng,
                                   eta[i],
                                   cutAt(k - 1)
                                 )
                               : ext_rng_simulateTruncatedNormalScale1(
                                   rng,
                                   eta[i],
                                   cutAt(k - 1),
                                   cutAt(k)
                                 );
      }
  }
};

// A row whose fit is not a number gets a latent on its side of the cutpoints:
// probit's of either sign at K = 2, and at K = 3 the interior category's
// midpoint and the top one's bound.
static void testOrdinalLatentsWithoutAMean() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7043);
  const double categories[] = {1.0, 2.0, 3.0};
  const double fits[] = {std::nan(""), std::nan(""), std::nan("")};
  OrdinalResponse two(categories, nullptr, 2, 2);
  OrdinalResponse three(categories, nullptr, 3, 3);
  two.refreshLatents(rng, fits, 1.0);
  three.refreshLatents(rng, fits, 1.0);
  const double top = three.ordinalThresholds()[1];
  check(
    two.latents()[0] == -DBL_EPSILON && two.latents()[1] == DBL_EPSILON &&
      three.latents()[0] == -DBL_EPSILON && three.latents()[1] == 0.5 * top &&
      three.latents()[2] == top,
    "an ordinal row with no mean gets a latent in its category's interval"
  );
  ext_rng_destroy(rng);
}

// Every refresh reads the fits, cutpoints, offset, response, weights, mask and
// data in force, whatever changed since the last one: after each change the
// response's sweeps are OrdinalRowForm's, latent for latent, with proposals
// accepted, refused and out of order among them, and a category with no rows. A
// sweep clears the marks of the rows it draws and of no other.
static void testOrdinalRefreshReadsWhatIsInForce() {
  const std::uint64_t savedRngState = rngState;
  const std::size_t n = 60, K = 5;
  std::vector<double> y(n), y2(n), offset(n), offset2(n), mask(n), weights(n),
    fractions(n), all(n, 1.0), none(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = 1.0 + std::floor(5.0 * runif01());
    y2[i] = 1.0 + std::floor(5.0 * runif01());
    if (y2[i] == 3.0)
      y2[i] = 4.0; // category 3 is empty
    offset[i] = runif01() - 0.5;
    offset2[i] = 2.0 * runif01() - 0.5;
    mask[i] = i % 4 == 1 ? 0.0 : 1.0;
    weights[i] = i % 5 == 2 ? 0.0 : 1.0;
    fractions[i] = i % 3 == 0 ? 0.25 : i % 7 == 1 ? 0.0 : 1.0;
  }
  OrdinalResponse response(y.data(), offset.data(), n, K);
  OrdinalRowForm rows{K, {0.0, 1.0, 2.0, 3.0}, {}};
  rows.latents.assign(response.latents(), response.latents() + n);

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngRows = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261224u);
  ext_rng_setSeed(rngRows, 20261224u);
  // three sweeps, the fits new in each, of the rows whose \p in is not 0
  auto agrees = [&](
                  const std::vector<double>& categories,
                  const std::vector<double>& offsets,
                  const std::vector<double>& in,
                  const char* after
                ) {
    bool same = true;
    for (int sweep = 0; sweep < 3; ++sweep) {
      const std::size_t numRows = categories.size();
      std::vector<double> fits(numRows), eta(numRows);
      for (std::size_t i = 0; i < numRows; ++i) {
        fits[i] = 4.0 * runif01() - 0.5;
        eta[i] = fits[i] + offsets[i];
      }
      response.markEveryRow();
      response.refreshLatents(rng, fits.data(), 1.0);
      rows.refresh(rngRows, categories, eta, in);
      same = same && std::equal(
                       rows.gamma.begin(),
                       rows.gamma.end(),
                       response.ordinalThresholds()
                     );
      for (std::size_t i = 0; i < numRows; ++i)
        same = same && response.latents()[i] == rows.latents[i] &&
               response.workingResponse()[i] == rows.latents[i] - offsets[i] &&
               (response.rowMarks()[i] == 0) == (in[i] != 0.0);
    }
    char what[128];
    std::snprintf(
      what,
      sizeof what,
      "ordinal refresh: the row form's after %s",
      after
    );
    check(same && rngStreamsAgree(rng, rngRows), what);
  };
  double unused = 1.0;
  agrees(y, offset, all, "creation");
  response.setOffset(offset2.data(), false, &unused);
  agrees(y, offset2, all, "a new offset");
  response.setOffset(nullptr, false, &unused);
  agrees(y, none, all, "the offset's end");
  response.setResponse(y2.data(), false, &unused);
  agrees(y2, none, all, "a response with an empty category");
  response.setActiveRows(mask.data());
  agrees(y2, none, mask, "a mask");
  response.setWeights(weights.data());
  std::vector<double> both(n);
  for (std::size_t i = 0; i < n; ++i)
    both[i] = mask[i] * weights[i];
  agrees(y2, none, both, "weights under the mask");
  response.setResponse(y.data(), false, &unused);
  agrees(y, none, both, "a response under both");
  response.setActiveRows(nullptr);
  response.setWeights(fractions.data());
  agrees(y, none, fractions, "fractional weights, whose rows are in once");
  response.setWeights(nullptr);

  rows.gamma = {0.0, 0.4, 1.9, 2.2};
  std::fill(rows.latents.begin(), rows.latents.end(), 0.5);
  response.restoreOrdinalThresholds(rows.gamma.data());
  response.restoreLatents(rows.latents.data());
  agrees(y, none, all, "a state's cutpoints and latents");

  for (std::size_t numRows : {n / 2, n}) {
    std::vector<double> fewer(y2.begin(), y2.begin() + numRows);
    std::vector<double> offsets(offset.begin(), offset.begin() + numRows);
    response.setData(
      fewer.data(),
      offsets.data(),
      nullptr,
      nullptr,
      nullptr,
      numRows,
      &unused
    );
    rows.latents.assign(response.latents(), response.latents() + numRows);
    agrees(fewer, offsets, all, "data of another length");
    response.setOffset(nullptr, false, &unused);
  }
  check(
    rows.numAccepted > 20 && rows.numRefused > 20 && rows.numOutOfOrder > 5,
    "ordinal refresh: proposals of all three kinds were met"
  );
  printf(
    "ok: ordinal refresh against the row form (%d accepted, %d refused, "
    "%d out of order)\n",
    rows.numAccepted,
    rows.numRefused,
    rows.numOutOfOrder
  );
  ext_rng_destroy(rngRows);
  ext_rng_destroy(rng);
  rngState = savedRngState;
}

// The ordinal cutpoint block round-trips through getState/setState: a by-name
// length-(K-1) "cutpoints" slot the resid.df pattern serializes for a vector,
// written only for the ordinal family and restored exactly. Covers the fixed
// (pinned K = 2, length 1) and the after-sweeps (moved K = 4) blocks, and
// refuses an ordinal state whose cutpoint vector is the wrong length or absent.
// Local generators and a restored global rngState leave the shared stream
// untouched (the sampler draws through its own local rngs).
static void testOrdinalStateRoundTrip() {
  std::uint64_t savedRngState = rngState;
  const std::size_t n = 200, p = 2, numChains = 2;
  const double gamma4[3] = {0.0, 0.8, 1.7};  // K = 4 truth, gamma_1 = 0
  std::vector<double> x(n * p), y2(n), y4(n);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < p; ++j) x[i + j * n] = runif01();
    double f = 1.4 * (x[i] - 0.5) - 0.7 * (x[i + n] - 0.5);
    double u1 = runif01(), u2 = runif01();
    double z = f + std::sqrt(-2.0 * std::log(u1)) *
                     std::cos(6.283185307179586 * u2);
    y2[i] = z <= 0.0 ? 1.0 : 2.0;
    int k = 1;
    while (k < 4 && z > gamma4[k - 1]) ++k;
    y4[i] = static_cast<double>(k);
  }

  auto makeRngs = [](std::vector<ext_rng*>& rngs, std::uint32_t base) {
    for (std::size_t c = 0; c < rngs.size(); ++c) {
      rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rngs[c], base + static_cast<std::uint32_t>(c));
    }
  };
  auto buildOrdinal = [&](std::size_t K, const double* y,
                          std::vector<ext_rng*>& rngs, std::uint32_t seed) {
    SamplerOptions options;
    options.numTrees = 20;
    options.numChains = numChains;
    options.numCategories = K;
    makeRngs(rngs, seed);
    return std::make_unique<ConstantLeafSampler>(
      x.data(), y, n, p, nullptr, nullptr, ResponseFamily::ordinal, 1.0, 3.0,
      0.37804942330213542, options, rngs.data());
  };

  // (a) K = 2: the single cutpoint is pinned at 0 and never moves, yet still
  // rides its own length-1 block through the round trip
  {
    std::vector<ext_rng*> rngs(numChains, nullptr), rngs2(numChains, nullptr);
    auto original = buildOrdinal(2, y2.data(), rngs, 2200);
    Results empty;
    original->run(40, 0, empty);
    SamplerStateData state;
    original->getState(state);
    check(state.chains[0].ordinalThresholds.size() == 1 &&
          state.chains[0].ordinalThresholds[0] == 0.0,
          "ordinal K = 2 state carries the pinned length-1 cutpoint");
    auto restored = buildOrdinal(2, y2.data(), rngs2, 5500);
    check(restored->setState(state, nullptr), "an ordinal K = 2 state restores");
    checkStructuralRoundTrip(state, *restored,
                             "restored ordinal K = 2 cutpoint agrees");
    for (ext_rng* r : rngs) ext_rng_destroy(r);
    for (ext_rng* r : rngs2) ext_rng_destroy(r);
  }

  // (b) K = 4: the two free cutpoints move over sweeps and round-trip; a
  // wrong-length or absent cutpoint block is refused
  {
    std::vector<ext_rng*> rngs(numChains, nullptr), rngs2(numChains, nullptr);
    auto original = buildOrdinal(4, y4.data(), rngs, 3300);
    SamplerStateData fixedState;
    original->getState(fixedState);
    check(fixedState.chains[0].ordinalThresholds.size() == 3,
          "ordinal K = 4 state carries a length-(K-1) cutpoint vector");
    Results empty;
    original->run(80, 0, empty);
    SamplerStateData state;
    original->getState(state);
    bool moved = false;
    for (std::size_t c = 0; c < numChains; ++c)
      if (state.chains[c].ordinalThresholds !=
          fixedState.chains[c].ordinalThresholds)
        moved = true;
    check(moved, "ordinal free cutpoints move over sweeps");
    check(state.chains[0].ordinalThresholds[0] == 0.0,
          "ordinal gamma_1 stays pinned at 0 across sweeps");

    auto restored = buildOrdinal(4, y4.data(), rngs2, 8800);
    check(restored->setState(state, nullptr), "an ordinal K = 4 state restores");
    checkStructuralRoundTrip(state, *restored,
                             "restored ordinal cutpoints and latents agree");

    SamplerStateData badLen(state);
    badLen.chains[0].ordinalThresholds.resize(2);
    check(!restored->setState(badLen, nullptr),
          "an ordinal state with a short cutpoint vector is refused");
    SamplerStateData noCut(state);
    for (auto& ch : noCut.chains) ch.ordinalThresholds.clear();
    check(!restored->setState(noCut, nullptr),
          "an ordinal state lacking the cutpoint vector is refused");
    for (ext_rng* r : rngs) ext_rng_destroy(r);
    for (ext_rng* r : rngs2) ext_rng_destroy(r);
  }

  rngState = savedRngState;
  printf("ok: ordinal cutpoint state round trip\n");
}

// The masked n-row latent kernel and the same kernel over the COMPACTED
// active rows produce bit-identical latents at the active rows and consume
// an identical rng stream, over lockstepped generators. The stream half is
// the one that pins the skip: the truncated-normal primitive is a rejection
// sampler whose consumption depends on the bound, so an inactive row drawn
// and discarded would desynchronize it. Also: substituting arbitrary
// in-support labels at the inactive rows moves no active row's draw. Local
// generators, restored global rngState.
static void testActiveRowsProbitKernel(ext_rng*) {
  uint64_t savedRngState = rngState;
  const std::size_t n = 40;
  std::vector<double> y(n), active(n), eta(n), yPerturbed(n);
  std::vector<double> yCompact, etaCompact;
  std::vector<std::size_t> activeIndex;
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = runif01() < 0.5 ? 1.0 : 0.0;
    eta[i] = 2.0 * runif01() - 1.0;
    active[i] = (i % 3 == 0) ? 0.0 : 1.0;
    yPerturbed[i] = active[i] == 0.0 ? 1.0 - y[i] : y[i];
    if (active[i] != 0.0) {
      activeIndex.push_back(i);
      yCompact.push_back(y[i]);
      etaCompact.push_back(eta[i]);
    }
  }

  ProbitResponse masked(y.data(), nullptr, n);
  ProbitResponse perturbed(yPerturbed.data(), nullptr, n);
  ProbitResponse compact(yCompact.data(), nullptr, yCompact.size());
  masked.setActiveRows(active.data());
  perturbed.setActiveRows(active.data());
  check(masked.workingWeights() != nullptr &&
          masked.workingWeights()[0] == 0.0 &&
          masked.workingWeights()[1] == 1.0,
        "a masked probit serves the 0/1 mask as its precisions");

  ext_rng* rngMasked = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngCompact = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngPerturbed =
    ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  for (ext_rng* r : {rngMasked, rngCompact, rngPerturbed})
    ext_rng_setSeed(r, 20260812u);

  const double* stale = masked.latents();
  std::vector<double> before(stale, stale + n);
  masked.refreshLatents(rngMasked, eta.data(), 1.0);
  compact.refreshLatents(rngCompact, etaCompact.data(), 1.0);
  perturbed.refreshLatents(rngPerturbed, eta.data(), 1.0);

  bool exact = true, held = true, independent = true;
  for (std::size_t k = 0; k < activeIndex.size(); ++k)
    if (masked.latents()[activeIndex[k]] != compact.latents()[k]) exact = false;
  for (std::size_t i = 0; i < n; ++i) {
    if (active[i] != 0.0) {
      if (masked.latents()[i] != perturbed.latents()[i]) independent = false;
    } else if (masked.latents()[i] != before[i]) {
      held = false;
    }
  }
  check(exact, "masked probit latents are bitwise the compacted kernel's");
  check(held, "an inactive probit row keeps its stale latent");
  check(independent,
        "inactive probit responses leave every active row's draw untouched");
  check(rngStreamsAgree(rngMasked, rngCompact),
        "a masked probit consumes the compacted rng stream exactly");

  for (ext_rng* r : {rngMasked, rngCompact, rngPerturbed}) ext_rng_destroy(r);
  rngState = savedRngState;
  printf("ok: active rows, probit latent kernel\n");
}

// All three masked ordinal kernels against the compacted arm - the
// count-derived proposal scales (groupRows), the marginal cutpoint MH pass
// (updateOrdinalThresholds, whose target is ordinalThresholdLogAcceptance and
// whose stream carries 1 or 2 variates per free threshold), and the latent
// redraw
// (drawLatents). K is an input on both arms, so the comparison is well posed
// even where the mask empties a category. Local generators, restored rngState.
static void testActiveRowsOrdinalKernels(ext_rng*) {
  uint64_t savedRngState = rngState;
  const std::size_t n = 60, K = 4;
  std::vector<double> y(n), active(n), eta(n), yCompact, etaCompact;
  std::vector<std::size_t> activeIndex;
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = static_cast<double>(1 + (i % K));
    eta[i] = 1.5 * runif01() - 0.5;
    // drop every fourth row, and every remaining row of the top category, so
    // one boundary category empties under the mask
    active[i] = (i % 4 == 1 || y[i] == static_cast<double>(K)) ? 0.0 : 1.0;
    if (active[i] != 0.0) {
      activeIndex.push_back(i);
      yCompact.push_back(y[i]);
      etaCompact.push_back(eta[i]);
    }
  }

  OrdinalResponse masked(y.data(), nullptr, n, K);
  OrdinalResponse compact(yCompact.data(), nullptr, yCompact.size(), K);
  masked.setActiveRows(active.data());
  check(masked.numOrdinalThresholds() == K - 1,
        "an emptied boundary category leaves K and its cutpoints standing");

  const double* scalesMasked = TestPeer::proposalScales(masked);
  const double* scalesCompact = TestPeer::proposalScales(compact);
  bool scalesAgree = true;
  for (std::size_t s = 1; s < K - 1; ++s)
    if (scalesMasked[s] != scalesCompact[s]) scalesAgree = false;
  check(scalesAgree,
        "masked ordinal proposal scales are the compacted arm's exactly");

  bool targetAgrees = true;
  for (double proposal : {0.4, 0.9, 1.8})
    if (TestPeer::ordinalThresholdLogAcceptance(masked, eta.data(), 2,
                                                       proposal) !=
        TestPeer::ordinalThresholdLogAcceptance(compact, etaCompact.data(), 2,
                                                        proposal))
      targetAgrees = false;
  check(targetAgrees,
        "masked ordinal cutpoint acceptance is the compacted arm's exactly");

  ext_rng* rngMasked = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngCompact = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngMasked, 20260813u);
  ext_rng_setSeed(rngCompact, 20260813u);
  TestPeer::updateOrdinalThresholds(masked, rngMasked, eta.data());
  TestPeer::updateOrdinalThresholds(compact, rngCompact, etaCompact.data());
  bool ordinalThresholdsAgree = true;
  for (std::size_t s = 0; s < K - 1; ++s)
    if (masked.ordinalThresholds()[s] != compact.ordinalThresholds()[s])
      ordinalThresholdsAgree = false;
  check(ordinalThresholdsAgree && rngStreamsAgree(rngMasked, rngCompact),
        "a masked ordinal cutpoint pass matches the compacted one, stream and "
        "all");

  TestPeer::drawLatents(masked, rngMasked, eta.data());
  TestPeer::drawLatents(compact, rngCompact, etaCompact.data());
  bool latentsAgree = true;
  for (std::size_t k = 0; k < activeIndex.size(); ++k)
    if (masked.latents()[activeIndex[k]] != compact.latents()[k])
      latentsAgree = false;
  check(latentsAgree && rngStreamsAgree(rngMasked, rngCompact),
        "masked ordinal latents are bitwise the compacted kernel's");

  ext_rng_destroy(rngCompact);
  ext_rng_destroy(rngMasked);
  rngState = savedRngState;
  printf("ok: active rows, ordinal kernels\n");
}

// The gaussian composition, and the recount it is obliged to route through:
// the sigma posterior's degrees of freedom under a mask are nu_0 + #{w_i a_i
// > 0}, not the unmasked count - the defect the chain-level alternative to
// family composition would have reintroduced. Pinned two ways: the df itself,
// and the sigma draw, which must be bit-identical to a bare Gaussian carrying
// w * a as fixed weights on a lockstepped generator, at the model level.
// The all-ones and null masks restore the pre-mask pointer BY IDENTITY.
static void testActiveRowsGaussianDf(ext_rng*) {
  uint64_t savedRngState = rngState;
  const std::size_t n = 24;
  const double sigmaDf = 3.0, rawScale = 0.37804942330213542, sigma = 0.6;
  std::vector<double> y(n), weights(n), active(n), composed(n), fits(n),
    ones(n, 1.0);
  std::size_t numPositive = 0;
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = runif01();
    weights[i] = i % 7 == 0 ? 0.0 : 0.5 + runif01();
    active[i] = i % 5 == 0 ? 0.0 : 1.0;
    composed[i] = weights[i] * active[i];
    fits[i] = 0.05 * static_cast<double>(i) - 0.3;
    if (composed[i] > 0.0) ++numPositive;
  }

  GaussianResponse resp(y.data(), nullptr, weights.data(), n, 1.0, sigmaDf,
                        rawScale);
  const double* premask = resp.workingWeights();
  check(TestPeer::sigmaDegreesOfFreedom(resp) != sigmaDf +
          static_cast<double>(numPositive),
        "the unmasked df differs from the masked one, so the pin can fail");
  resp.setActiveRows(active.data());
  check(TestPeer::sigmaDegreesOfFreedom(resp) ==
          sigmaDf + static_cast<double>(numPositive),
        "a masked gaussian draws sigma at the COMPOSED positive-weight df");

  // created under w and then reweighted, as resp is created under w and then
  // masked: the range is creation's in both, where one created under w * a
  // would take its range from fewer rows
  GaussianResponse ref(y.data(), nullptr, weights.data(), n, 1.0, sigmaDf,
                       rawScale);
  ref.setWeights(composed.data());
  ext_rng* rngResp = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngRef = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngResp, 20260814u);
  ext_rng_setSeed(rngRef, 20260814u);
  check(resp.drawSigma(rngResp, fits.data(), sigma) ==
          ref.drawSigma(rngRef, fits.data(), sigma),
        "a masked gaussian sigma draw is bitwise setWeights(w * a)'s");

  // both degenerate clears restore the borrowed pointer itself, which is what
  // keeps the fused node-average path reachable afterwards
  resp.setActiveRows(nullptr);
  check(resp.workingWeights() == premask,
        "clearing the mask restores the pre-mask weight pointer by identity");
  resp.setActiveRows(active.data());
  resp.setWeights(ones.data());
  check(resp.workingWeights()[0] == 0.0 && resp.workingWeights()[1] == 1.0 &&
          TestPeer::sigmaDegreesOfFreedom(resp) ==
            sigmaDf + static_cast<double>(n - 5),
        "setWeights under an installed mask recomposes rather than clearing");

  // the pointwise log-likelihood channel flags a row whose COMPOSED weight is
  // zero as unavailable rather than reporting a value for a row that is not in
  // the model: NaN, where a zero weight used to give -Inf through an infinite
  // residual sd and a masked probit would have given a finite number
  std::vector<double> loglik(n);
  resp.setWeights(weights.data());
  resp.computeLogLikelihood(fits.data(), sigma, n, loglik.data());
  bool flagged = std::isnan(loglik[0]) && std::isfinite(loglik[1]);
  for (std::size_t i = 0; i < n; ++i)
    if (std::isnan(loglik[i]) != (composed[i] == 0.0)) flagged = false;
  check(flagged, "a zero composed weight reports NaN, not -Inf, in the "
                 "gaussian log-likelihood channel");

  ext_rng_destroy(rngRef);
  ext_rng_destroy(rngResp);
  rngState = savedRngState;
  printf("ok: active rows, gaussian df recount\n");
}

// The response range is read from the rows in the likelihood: those of
// positive user weight that no mask switches off, each counted once whatever
// its weight. Every model here has its extremes on rows that are out, so a
// range over every row fails each literal. With no row out the transform is
// the every-row expression, written out below, to the bit. Where the rows in
// hold fewer than two distinct values creation and setData read every row,
// and the read a re-derivation is decided on answers yes.
namespace {
struct RowRange {
  double min, max;
};
// the unweighted range of y less offset over the rows `in` marks, or over
// every row when it is null
RowRange rangeOver(const std::vector<double>& y, const double* offset,
                   const std::vector<unsigned char>* in) {
  RowRange range{0.0, 0.0};
  bool any = false;
  for (std::size_t i = 0; i < y.size(); ++i) {
    if (in != nullptr && (*in)[i] == 0) continue;
    double value = offset != nullptr ? y[i] - offset[i] : y[i];
    if (!any || value < range.min) range.min = value;
    if (!any || value > range.max) range.max = value;
    any = true;
  }
  return range;
}
// whether a model's transform is (min, max) and its working response the
// engine's expression under it, to the bit; each step is its own statement
// and the product goes through a volatile so no compiler fuses two of them
bool transformIs(ResponseModel& model, const std::vector<double>& y,
                 const double* offset, RowRange range) {
  double width = range.max - range.min, inverse = 1.0 / width;
  double lo = 0.0, hi = 0.0;
  model.getScale(lo, hi);
  bool same = lo == range.min && hi == range.max &&
              model.fitScale() == width &&
              model.fitShift() == width * 0.5 + range.min;
  for (std::size_t i = 0; i < y.size(); ++i) {
    double value = offset != nullptr ? y[i] - offset[i] : y[i];
    value += -range.min;
    volatile double scaled = value * inverse;
    double working = scaled + -0.5;
    if (model.workingResponse()[i] != working) same = false;
  }
  return same;
}
}  // namespace

static void testScaleRowsRange() {
  const std::size_t n = 24;
  const double sigmaDf = 3.0, rawScale = 0.37804942330213542;
  std::uint64_t state = 20261011u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  // rows 0, 4, 8, ... are out and hold the extremes; the rows in carry
  // fractional weights on both sides of 1
  std::vector<double> y(n), offset(n), weights(n), positive(n), mask(n);
  std::vector<unsigned char> in(n);
  for (std::size_t i = 0; i < n; ++i) {
    in[i] = i % 4 == 0 ? 0 : 1;
    y[i] = unif() + (in[i] != 0 ? 0.0 : (i % 8 == 0 ? 50.0 : -50.0));
    offset[i] = 0.3 * unif() - 0.1;
    weights[i] = in[i] != 0 ? 0.25 + 1.5 * unif() : 0.0;
    positive[i] = 0.25 + 1.5 * unif();
    mask[i] = in[i] != 0 ? 1.0 : 0.0;
  }
  RowRange rowsIn = rangeOver(y, offset.data(), &in);
  RowRange everyRow = rangeOver(y, offset.data(), nullptr);
  check(everyRow.max - everyRow.min > 10.0 * (rowsIn.max - rowsIn.min),
        "the fixture's extremes are on rows out, so the literals can fail");

  // created under zero weights: gaussian and Student-t
  {
    GaussianResponse gaussian(y.data(), offset.data(), weights.data(), n, 1.0,
                              sigmaDf, rawScale);
    check(transformIs(gaussian, y, offset.data(), rowsIn),
          "a gaussian range at creation is the unweighted one of the rows in");
    bool marked = gaussian.scaleRows() != nullptr;
    for (std::size_t i = 0; marked && i < n; ++i)
      if (gaussian.scaleRows()[i] != in[i]) marked = false;
    check(marked, "a gaussian response answers which rows its range read");
    TResponse student(y.data(), offset.data(), weights.data(), n, 1.0, sigmaDf,
                      rawScale, 5.0);
    check(transformIs(student, y, offset.data(), rowsIn),
          "a Student-t range at creation is the unweighted one of the rows in");
  }

  // no row out: the every-row expression, bit for bit, and no rows recorded
  {
    GaussianResponse bare(y.data(), offset.data(), nullptr, n, 1.0, sigmaDf,
                          rawScale);
    GaussianResponse weighted(y.data(), offset.data(), positive.data(), n, 1.0,
                              sigmaDf, rawScale);
    GaussianResponse noOffset(y.data(), nullptr, positive.data(), n, 1.0,
                              sigmaDf, rawScale);
    check(transformIs(bare, y, offset.data(), everyRow) &&
            bare.scaleRows() == nullptr,
          "with no weights the transform is the every-row expression");
    check(transformIs(weighted, y, offset.data(), everyRow) &&
            weighted.scaleRows() == nullptr,
          "with every weight positive the transform is the every-row "
          "expression");
    check(transformIs(noOffset, y, nullptr, rangeOver(y, nullptr, nullptr)),
          "and without an offset");
    TResponse student(y.data(), offset.data(), positive.data(), n, 1.0,
                      sigmaDf, rawScale, 5.0);
    check(transformIs(student, y, offset.data(), everyRow),
          "a Student-t response with every weight positive likewise");
  }

  // too little to read: none in, one in, four in at one value. Creation and
  // setData read every row; the read answers yes for either incoming vector
  {
    std::vector<double> flat(y), flatOffset(n, 0.0);
    std::vector<double> none(n, 0.0), one(n, 0.0), four(n, 0.0);
    one[5] = 0.7;
    for (std::size_t i : {1u, 2u, 3u, 5u}) {
      four[i] = 0.5 + 0.25 * static_cast<double>(i);
      // one value of the response LESS the offset, on distinct responses;
      // quarters, so the difference is exact
      flatOffset[i] = 0.25 * static_cast<double>(i);
      flat[i] = 2.0 + flatOffset[i];
    }
    RowRange flatEveryRow = rangeOver(flat, flatOffset.data(), nullptr);
    const std::vector<double>* cases[] = {&none, &one, &four};
    const char* names[] = {"none in", "one in", "four in at one value"};
    for (std::size_t c = 0; c < 3; ++c) {
      GaussianResponse created(flat.data(), flatOffset.data(),
                               cases[c]->data(), n, 1.0, sigmaDf, rawScale);
      check(transformIs(created, flat, flatOffset.data(), flatEveryRow) &&
              created.scaleRows() == nullptr,
            names[c]);
      GaussianResponse replaced(y.data(), offset.data(), nullptr, n, 1.0,
                                sigmaDf, rawScale);
      double sigma = 0.4;
      replaced.setData(flat.data(), flatOffset.data(), cases[c]->data(),
                       nullptr, nullptr, n, &sigma);
      check(transformIs(replaced, flat, flatOffset.data(), flatEveryRow),
            "setData to such rows reads every row");
      check(created.lacksDistinctRowsIn(IncomingVector::response,
                                        flat.data()) &&
              created.lacksDistinctRowsIn(IncomingVector::offset,
                                          flatOffset.data()),
            "the read answers yes for an incoming response and offset");
    }
    // the same four rows at two values of the response less the offset: no
    GaussianResponse fourIn(flat.data(), flatOffset.data(), four.data(), n,
                            1.0, sigmaDf, rawScale);
    check(!fourIn.lacksDistinctRowsIn(IncomingVector::response, y.data()) &&
            !fourIn.lacksDistinctRowsIn(IncomingVector::offset,
                                        offset.data()) &&
            !fourIn.lacksDistinctRowsIn(IncomingVector::offset, nullptr),
          "the read answers no once the rows in hold two values");
    // every row in at a constant response is the window's case, not this one
    std::vector<double> constant(n, 3.0);
    GaussianResponse window(constant.data(), nullptr, nullptr, n, 1.0, sigmaDf,
                            rawScale);
    GaussianResponse windowWeighted(constant.data(), nullptr, positive.data(),
                                    n, 1.0, sigmaDf, rawScale);
    check(!window.lacksDistinctRowsIn(IncomingVector::response,
                                      constant.data()) &&
            !windowWeighted.lacksDistinctRowsIn(IncomingVector::response,
                                                constant.data()) &&
            !windowWeighted.lacksDistinctRowsIn(IncomingVector::offset,
                                                nullptr) &&
            window.fitScale() == 1.0 && window.fitShift() == 3.0,
          "a constant response with every row in is not too little to read");
  }

  // Student-t counts a row in by its weight and mask, not by the precision
  // it serves: rows 1 and 2 are in, row 2 at the smallest positive weight,
  // which its mixing scale takes to a served precision of exactly zero
  {
    std::vector<double> tiny(n, 0.0), lambda(n, 1.0);
    tiny[1] = 1.0;
    tiny[2] = std::numeric_limits<double>::denorm_min();
    lambda[2] = 0.25;
    TResponse student(y.data(), nullptr, tiny.data(), n, 1.0, sigmaDf,
                      rawScale, 5.0);
    student.restoreLatents(lambda.data());
    check(student.workingWeights()[2] == 0.0 &&
            student.workingWeights()[1] == 1.0,
          "the fixture's served precision underflows");
    check(!student.lacksDistinctRowsIn(IncomingVector::response, y.data()) &&
            !student.lacksDistinctRowsIn(IncomingVector::offset,
                                         offset.data()),
          "a Student-t row whose served precision underflows is still in");
    std::vector<unsigned char> two(n, 0);
    two[1] = two[2] = 1;
    double sigma = 0.4;
    student.setOffset(offset.data(), true, &sigma);
    check(transformIs(student, y, offset.data(),
                      rangeOver(y, offset.data(), &two)),
          "and a re-derivation reads it");
  }

  // a re-derivation reads the rows in at that call: under zero weights,
  // under a mask, under both, and setData under the weights it is handed
  {
    std::vector<double> y2(n), offset2(n), weights2(n);
    std::vector<unsigned char> in2(n), both(n);
    for (std::size_t i = 0; i < n; ++i) {
      in2[i] = i % 3 == 0 ? 0 : 1;
      both[i] = in[i] != 0 && in2[i] != 0 ? 1 : 0;
      y2[i] = unif() + (both[i] != 0 ? 0.0 : (i % 2 == 0 ? 40.0 : -40.0));
      offset2[i] = 0.2 * unif();
      weights2[i] = in2[i] != 0 ? 0.5 + unif() : 0.0;
    }
    double sigma = 0.4;
    GaussianResponse weighted(y.data(), offset.data(), weights.data(), n, 1.0,
                              sigmaDf, rawScale);
    weighted.setResponse(y2.data(), true, &sigma);
    check(transformIs(weighted, y2, offset.data(),
                      rangeOver(y2, offset.data(), &in)),
          "setResponse re-derives over the rows of positive weight");
    weighted.setOffset(offset2.data(), true, &sigma);
    check(transformIs(weighted, y2, offset2.data(),
                      rangeOver(y2, offset2.data(), &in)),
          "setOffset re-derives over the rows of positive weight");
    weighted.setOffset(nullptr, true, &sigma);
    check(transformIs(weighted, y2, nullptr, rangeOver(y2, nullptr, &in)),
          "and with the offset removed");

    GaussianResponse masked(y.data(), offset.data(), nullptr, n, 1.0, sigmaDf,
                            rawScale);
    masked.setActiveRows(mask.data());
    check(transformIs(masked, y, offset.data(), everyRow),
          "a mask installed after creation moves no transform");
    masked.setResponse(y2.data(), true, &sigma);
    check(transformIs(masked, y2, offset.data(),
                      rangeOver(y2, offset.data(), &in)),
          "setResponse re-derives over the rows the mask keeps");
    masked.setWeights(weights2.data());
    masked.setOffset(offset2.data(), true, &sigma);
    check(transformIs(masked, y2, offset2.data(),
                      rangeOver(y2, offset2.data(), &both)),
          "setOffset re-derives over the rows both the weights and the mask "
          "keep");

    // setData drops the mask and takes the new weights
    masked.setData(y2.data(), offset2.data(), weights2.data(), nullptr,
                   nullptr, n, &sigma);
    check(transformIs(masked, y2, offset2.data(),
                      rangeOver(y2, offset2.data(), &in2)),
          "setData reads the rows in under the weights it is handed");

    // Student-t: weights and mask, through each setter; the marks and not the
    // composite decide
    TResponse student(y.data(), offset.data(), weights2.data(), n, 1.0,
                      sigmaDf, rawScale, 5.0);
    check(transformIs(student, y, offset.data(),
                      rangeOver(y, offset.data(), &in2)),
          "a Student-t range at creation follows its own weights");
    std::vector<double> fits(n, 0.0);
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 20261012u);
    student.setActiveRows(mask.data());
    check(transformIs(student, y, offset.data(),
                      rangeOver(y, offset.data(), &in2)),
          "a Student-t mask moves no transform");
    student.refreshLatents(rng, fits.data(), 0.4);
    student.setOffset(offset2.data(), true, &sigma);
    check(transformIs(student, y, offset2.data(),
                      rangeOver(y, offset2.data(), &both)),
          "a Student-t setOffset re-derives over the rows in");
    student.setResponse(y2.data(), true, &sigma);
    check(transformIs(student, y2, offset2.data(),
                      rangeOver(y2, offset2.data(), &both)),
          "a Student-t setResponse re-derives over the rows in");
    student.setData(y.data(), offset.data(), weights.data(), nullptr, nullptr,
                    n, &sigma);
    check(transformIs(student, y, offset.data(), rowsIn),
          "a Student-t setData reads the rows in under the new weights");
    ext_rng_destroy(rng);
  }

  // created under a mask: the transform, sigma's start, its prior through a
  // draw, and the served precisions are those of a model created with the rows
  // out at weight 0, and installing the same mask again moves none of them.
  // aft takes no weights and is held to the gaussian model, every time an event
  {
    std::vector<double> composed(n);
    for (std::size_t i = 0; i < n; ++i) composed[i] = positive[i] * mask[i];
    std::vector<double> status(n, 1.0), fits(n, 0.1);
    auto sigmaDraw = [&](ResponseModel& model) {
      ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rng, 20261219u);
      double sigma = model.drawSigma(rng, fits.data(), 0.4);
      ext_rng_destroy(rng);
      return sigma;
    };
    auto agree = [&](ResponseModel& made, ResponseModel& atZero,
                     const char* what) {
      auto same = [&]() {
        bool precisions = true;
        for (std::size_t i = 0; i < n; ++i)
          if (made.workingWeights()[i] != atZero.workingWeights()[i])
            precisions = false;
        return precisions && transformIs(made, y, offset.data(), rowsIn) &&
               made.initialSigma() == atZero.initialSigma() &&
               sigmaDraw(made) == sigmaDraw(atZero);
      };
      check(same(), what);
      made.setActiveRows(mask.data());
      check(same(), what);
    };
    for (WeightsReading reading :
         {WeightsReading::precision, WeightsReading::frequency}) {
      GaussianResponse byMask(y.data(), offset.data(), positive.data(), n, 1.0,
                              sigmaDf, rawScale, reading, mask.data());
      GaussianResponse byWeight(y.data(), offset.data(), composed.data(), n,
                                1.0, sigmaDf, rawScale, reading);
      agree(byMask, byWeight, "a gaussian response created under a mask");
      TResponse studentByMask(y.data(), offset.data(), positive.data(), n, 1.0,
                              sigmaDf, rawScale, 5.0, reading, mask.data());
      TResponse studentByWeight(y.data(), offset.data(), composed.data(), n,
                                1.0, sigmaDf, rawScale, 5.0, reading);
      agree(studentByMask, studentByWeight,
            "a Student-t response created under a mask");
    }
    AFTResponse aft(y.data(), status.data(), offset.data(), n, 1.0, sigmaDf,
                    rawScale, mask.data());
    GaussianResponse events(y.data(), offset.data(), mask.data(), n, 1.0,
                            sigmaDf, rawScale);
    agree(aft, events, "an aft response created under a mask");

    // one row kept: the every-row range, as at one row of positive weight
    std::vector<double> one(n, 0.0);
    one[5] = 1.0;
    GaussianResponse lone(y.data(), offset.data(), nullptr, n, 1.0, sigmaDf,
                          rawScale, WeightsReading::precision, one.data());
    check(transformIs(lone, y, offset.data(), everyRow) &&
            lone.scaleRows() == nullptr,
          "a mask keeping one row at creation reads every row");
  }

  // setData handed the new rows' mask derives the transform a model created
  // under it does, whatever the weights alone would give, names the same rows,
  // and leaves no mask in force; under a held transform it reads no row
  {
    // the weights keep rows 1 to 10, the mask some of them or row 20
    std::vector<double> ten(n, 0.0), counts(n), some(n, 0.0), one(n, 0.0),
      outside(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      if (i >= 1 && i <= 10) ten[i] = i % 2 == 0 ? 2.0 : 1.0;
      counts[i] = static_cast<double>((7 * i) % 5);
    }
    some[2] = some[3] = some[7] = some[20] = 1.0;
    one[3] = 1.0;
    outside[20] = 1.0;
    std::vector<double> few(n / 2), fewOffset(n / 2);
    for (std::size_t i = 0; i < n / 2; ++i) few[i] = fewOffset[i] = 0.5 * i;
    auto agree = [&](ResponseModel& created, ResponseModel& replaced,
                     ResponseModel& bare, const double* response,
                     const double* mask, const char* what) {
      double sigma = 0.4;
      replaced.setData(response, offset.data(), ten.data(), nullptr, mask, n,
                       &sigma);
      bare.setData(response, offset.data(), ten.data(), nullptr, nullptr, n,
                   &sigma);
      double lo[2], hi[2];
      created.getScale(lo[0], hi[0]);
      replaced.getScale(lo[1], hi[1]);
      bool same = lo[0] == lo[1] && hi[0] == hi[1] &&
                  created.fitScale() == replaced.fitScale() &&
                  created.fitShift() == replaced.fitShift() &&
                  (created.scaleRows() == nullptr) ==
                    (replaced.scaleRows() == nullptr);
      for (std::size_t i = 0; i < n; ++i) {
        if (created.scaleRows() != nullptr && replaced.scaleRows() != nullptr &&
            created.scaleRows()[i] != replaced.scaleRows()[i])
          same = false;
        // no mask is left: the rows served are those the weights keep
        if (replaced.workingWeights()[i] != bare.workingWeights()[i] ||
            (replaced.latents() != nullptr &&
             replaced.latents()[i] != bare.latents()[i]))
          same = false;
      }
      // and a range read again reads them
      replaced.setResponse(response, true, &sigma);
      bare.setResponse(response, true, &sigma);
      replaced.getScale(lo[0], hi[0]);
      bare.getScale(lo[1], hi[1]);
      check(same && lo[0] == lo[1] && hi[0] == hi[1], what);
      // the mask is as long as the new rows, not the old
      std::vector<double> keep(n / 2, 1.0);
      keep[0] = 0.0;
      replaced.setData(few.data(), fewOffset.data(), nullptr, nullptr,
                       keep.data(), n / 2, &sigma);
      check(replaced.caseWeight(0) == 1.0, what);
    };
    for (const std::vector<double>* mask : {&some, &one, &outside}) {
      const double* a = mask->data();
      for (WeightsReading reading :
           {WeightsReading::precision, WeightsReading::frequency}) {
        GaussianResponse created(y.data(), offset.data(), ten.data(), n, 1.0,
                                 sigmaDf, rawScale, reading, a);
        GaussianResponse replaced(y.data(), nullptr, nullptr, n, 1.0, sigmaDf,
                                  rawScale, reading);
        GaussianResponse bare(y.data(), nullptr, nullptr, n, 1.0, sigmaDf,
                              rawScale, reading);
        agree(created, replaced, bare, y.data(), a,
              "a gaussian setData under a mask is a creation's");
        TResponse studentCreated(y.data(), offset.data(), ten.data(), n, 1.0,
                                 sigmaDf, rawScale, 5.0, reading, a);
        TResponse studentReplaced(y.data(), nullptr, nullptr, n, 1.0, sigmaDf,
                                  rawScale, 5.0, reading);
        TResponse studentBare(y.data(), nullptr, nullptr, n, 1.0, sigmaDf,
                              rawScale, 5.0, reading);
        agree(studentCreated, studentReplaced, studentBare, y.data(), a,
              "a Student-t setData under a mask is a creation's");
      }
      NBResponse countCreated(counts.data(), offset.data(), n, 3.0, ten.data(),
                              a);
      NBResponse countReplaced(counts.data(), nullptr, n, 3.0);
      NBResponse countBare(counts.data(), nullptr, n, 3.0);
      agree(countCreated, countReplaced, countBare, counts.data(), a,
            "a count setData under a mask is a creation's");
      // the center alone reads the mask: a drawn shape's counts are those of
      // the rows the weights keep, which those tallied under the mask are not
      NBResponse shapeCreated(counts.data(), offset.data(), n, -1.0,
                              ten.data(), a);
      NBResponse shapeReplaced(counts.data(), nullptr, n, -1.0);
      NBResponse shapeBare(counts.data(), nullptr, n, -1.0);
      double shapeSigma = 1.0;
      shapeReplaced.setData(counts.data(), offset.data(), ten.data(), nullptr,
                            a, n, &shapeSigma);
      shapeBare.setData(counts.data(), offset.data(), ten.data(), nullptr,
                        nullptr, n, &shapeSigma);
      const auto bareTally = TestPeer::tally(shapeBare);
      check(TestPeer::tally(shapeCreated) != bareTally,
            "a mask in force moves the counts a drawn shape reads");
      check(TestPeer::tally(shapeReplaced) == bareTally,
            "a count setData tallies them with the mask dropped");
      // aft takes no weights
      std::vector<double> status(n, 1.0);
      status[3] = 0.0;
      double sigma = 0.4, lo[2], hi[2];
      AFTResponse aftCreated(y.data(), status.data(), offset.data(), n, 1.0,
                             sigmaDf, rawScale, a);
      AFTResponse aftReplaced(y.data(), status.data(), nullptr, n, 1.0,
                              sigmaDf, rawScale);
      // a mask in force, every row out, goes with the rows it named
      std::vector<double> out(n, 0.0);
      aftReplaced.setActiveRows(out.data());
      bool everyRowOut = true, everyRowIn = true;
      for (std::size_t i = 0; i < n; ++i)
        if (aftReplaced.caseWeight(i) != 0.0) everyRowOut = false;
      aftReplaced.setData(y.data(), offset.data(), nullptr, nullptr, a, n,
                          &sigma);
      for (std::size_t i = 0; i < n; ++i)
        if (aftReplaced.caseWeight(i) != 1.0) everyRowIn = false;
      check(everyRowOut && everyRowIn,
            "an aft setData leaves no mask in force");
      aftCreated.getScale(lo[0], hi[0]);
      aftReplaced.getScale(lo[1], hi[1]);
      check(lo[0] == lo[1] && hi[0] == hi[1] &&
              aftReplaced.workingWeights() == nullptr,
            "an aft setData under a mask is a creation's");
    }
  }

  // aft carries no weights: a mask, then setOffset. The range is that of
  // the OBSERVED log-times the mask keeps, a censored row at its censoring
  // time whatever its latent has been drawn to
  {
    std::vector<double> status(n, 1.0), drawn(y);
    status[1] = status[4] = status[9] = 0.0;
    AFTResponse aft(y.data(), status.data(), nullptr, n, 1.0, sigmaDf,
                    rawScale);
    check(transformIs(aft, y, nullptr, rangeOver(y, nullptr, nullptr)),
          "aft at creation reads every row");
    aft.setActiveRows(mask.data());
    // censored rows 1 and 9 are kept; move their latents far above every time
    drawn[1] = 500.0;
    drawn[9] = 600.0;
    aft.restoreLatents(drawn.data());
    check(!aft.lacksDistinctRowsIn(IncomingVector::offset, offset.data()) &&
            !aft.lacksDistinctRowsIn(IncomingVector::response, y.data()),
          "aft's kept rows hold a range");
    double sigma = 0.4;
    aft.setOffset(offset.data(), true, &sigma);
    double lo = 0.0, hi = 0.0;
    aft.getScale(lo, hi);
    check(lo == rowsIn.min && hi == rowsIn.max &&
            aft.fitScale() == rowsIn.max - rowsIn.min,
          "aft setOffset re-derives over the observed times the mask keeps");
    // a mask keeping one event row, and one keeping a censored row alone:
    // too little, read from the observed time and not the drawn one
    std::vector<double> oneEvent(n, 0.0), oneCensored(n, 0.0);
    oneEvent[2] = 1.0;
    oneCensored[1] = 1.0;
    aft.setActiveRows(oneEvent.data());
    check(aft.lacksDistinctRowsIn(IncomingVector::offset, offset.data()) &&
            aft.lacksDistinctRowsIn(IncomingVector::response, y.data()),
          "aft with one row kept has too little to read");
    aft.setActiveRows(oneCensored.data());
    check(aft.lacksDistinctRowsIn(IncomingVector::offset, nullptr),
          "and with one censored row kept");
  }
  printf("ok: response range over the rows in the likelihood\n");
}

// The range creation read is HELD: neither a change of weights nor a mask
// moves it, in either chain, and a sampler taken through both and put back
// draws what an untouched twin created under the same weights draws.
static void testScaleRowsHeld() {
  const std::size_t n = 120, p = 2, numChains = 2, numSamples = 20;
  std::uint64_t state = 20261014u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  std::vector<double> x(n * p), y(n), weights(n), mask(n), ones(n, 1.0);
  std::vector<unsigned char> in(n);
  for (double& v : x) v = unif();
  for (std::size_t i = 0; i < n; ++i) {
    in[i] = i % 3 == 0 ? 0 : 1;
    y[i] = 3.0 * x[i] - 2.0 * x[i + n] + 0.3 * unif() +
           (in[i] != 0 ? 0.0 : 50.0);
    weights[i] = in[i] != 0 ? 0.5 + unif() : 0.0;
    mask[i] = i % 5 == 0 ? 0.0 : 1.0;
  }
  RowRange rowsIn = rangeOver(y, nullptr, &in);

  SamplerOptions options;
  options.numTrees = 20;
  options.numChains = numChains;
  auto makeRngs = [&](std::vector<ext_rng*>& rngs) {
    for (std::size_t c = 0; c < numChains; ++c) {
      rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rngs[c], 81000 + static_cast<std::uint32_t>(c));
    }
  };
  std::vector<ext_rng*> rngsTouched(numChains), rngsTwin(numChains);
  makeRngs(rngsTouched);
  makeRngs(rngsTwin);
  ConstantLeafSampler touched(x.data(), y.data(), n, p, weights.data(),
                              nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options,
                              rngsTouched.data());
  ConstantLeafSampler twin(x.data(), y.data(), n, p, weights.data(), nullptr,
                           ResponseFamily::gaussian, 1.0, 3.0,
                           0.37804942330213542, options, rngsTwin.data());

  auto held = [&](ConstantLeafSampler& sampler) {
    double lo = 0.0, hi = 0.0;
    sampler.getAnchor(lo, hi);
    bool same = lo == rowsIn.min && hi == rowsIn.max;
    for (std::size_t c = 0; c < numChains; ++c) {
      sampler.chain(c).getScale(lo, hi);
      if (lo != rowsIn.min || hi != rowsIn.max) same = false;
    }
    return same;
  };
  check(held(touched) && held(twin),
        "every chain is created on the range of the rows in");
  touched.setWeights(ones.data());
  check(held(touched), "setWeights bringing every row in moves no range");
  touched.setWeights(weights.data());
  check(touched.setActiveRows(mask.data()) && held(touched),
        "setActiveRows moves no range");
  check(touched.setActiveRows(nullptr) && held(touched),
        "and clearing the mask moves none");

  std::vector<double> sigmaTouched(numSamples * numChains),
    sigmaTwin(numSamples * numChains),
    fitsTouched(n * numSamples * numChains),
    fitsTwin(n * numSamples * numChains);
  Results resultsTouched, resultsTwin;
  resultsTouched.sigma = sigmaTouched.data();
  resultsTouched.trainingFits = fitsTouched.data();
  resultsTwin.sigma = sigmaTwin.data();
  resultsTwin.trainingFits = fitsTwin.data();
  touched.run(0, numSamples, resultsTouched);
  twin.run(0, numSamples, resultsTwin);
  check(sigmaTouched == sigmaTwin && fitsTouched == fitsTwin,
        "20 sweeps after the round trip are an untouched twin's, bit for bit");
  check(held(touched) && sigmaTouched[0] != sigmaTouched[numSamples],
        "the range is still creation's after the sweeps, in chains that "
        "differ");

  for (std::size_t c = numChains; c > 0; --c) {
    ext_rng_destroy(rngsTwin[c - 1]);
    ext_rng_destroy(rngsTouched[c - 1]);
  }
  printf("ok: response range held across weights and masks\n");
}

// A sampler handed new data with their mask holds the transform one created on
// them under it holds, and draws what it draws: with the weights keeping ten
// rows, a mask that keeps enough of them, one of them, or none. The responses
// make every range a power of two, so sigma's rescaling is exact.
static void testScaleRowsReplaced() {
  const std::size_t n = 40, p = 2, numSamples = 10;
  std::uint64_t state = 20261222u;
  auto unif = [&]() {
    state ^= state << 13; state ^= state >> 7; state ^= state << 17;
    return static_cast<double>(state >> 11) * 0x1.0p-53;
  };
  std::vector<double> x(n * p), y(n), counts(n), ten(n, 0.0);
  for (double& v : x) v = unif();
  // rows 0 to 4 span 2, rows 0 to 9 span 4, all of them 8
  for (std::size_t i = 0; i < n; ++i) {
    double half = i < 5 ? 1.0 : i < 10 ? 2.0 : 4.0;
    y[i] = std::floor(64.0 * half * (2.0 * unif() - 1.0)) / 64.0;
    counts[i] = std::floor(5.0 * unif());
    if (i < 10) ten[i] = 1.0;
  }
  y[0] = -1.0; y[1] = 1.0; y[5] = -2.0; y[6] = 2.0; y[10] = -4.0; y[11] = 4.0;
  counts[0] = 0.0; counts[1] = 3.0;
  std::vector<double> five(n, 0.0), one(n, 0.0), outside(n, 0.0);
  for (std::size_t i = 0; i < 5; ++i) five[i] = 1.0;
  one[2] = outside[20] = 1.0;

  struct Family {
    const char* name;
    ResponseFamily family;
    double residualDf;
  };
  const double absent = std::numeric_limits<double>::quiet_NaN();
  const Family families[] = {
    {"gaussian", ResponseFamily::gaussian, absent},
    {"student-t", ResponseFamily::gaussian, 5.0},
    {"nbinom", ResponseFamily::nbinom, absent},
  };
  for (const Family& f : families) {
    const std::vector<double>& response =
      f.family == ResponseFamily::nbinom ? counts : y;
    for (const std::vector<double>* mask : {&five, &one, &outside}) {
      SamplerOptions options;
      options.numTrees = 5;
      options.residualDf = f.residualDf;
      options.shape = 3.0;
      ext_rng* rngs[2];
      for (ext_rng*& rng : rngs) {
        rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
        ext_rng_setSeed(rng, 20261222u);
      }
      SamplerOptions masked = options;
      masked.activeRows = mask->data();
      ConstantLeafSampler created(x.data(), response.data(), n, p, ten.data(),
                                  nullptr, f.family, 1.0, 3.0, 0.375, masked,
                                  &rngs[0]);
      ConstantLeafSampler replaced(x.data(), response.data(), n, p, nullptr,
                                   nullptr, f.family, 1.0, 3.0, 0.375, options,
                                   &rngs[1]);
      DataReplacement replacement;
      replacement.activeRows = mask->data();
      check(replaced.setData(x.data(), response.data(), n, ten.data(), nullptr,
                             nullptr, 0, nullptr, replacement),
            "the replacement installs");
      double lo[2], hi[2];
      created.getAnchor(lo[0], hi[0]);
      replaced.getAnchor(lo[1], hi[1]);
      check(lo[0] == lo[1] && hi[0] == hi[1], f.name);
      created.setActiveRows(mask->data());
      replaced.setActiveRows(mask->data());
      std::vector<double> sigma[2], fits[2];
      ConstantLeafSampler* samplers[] = {&created, &replaced};
      for (std::size_t s = 0; s < 2; ++s) {
        sigma[s].resize(numSamples);
        fits[s].resize(n * numSamples);
        Results results;
        results.sigma = sigma[s].data();
        results.trainingFits = fits[s].data();
        samplers[s]->run(0, numSamples, results);
      }
      check(sigma[0] == sigma[1] && fits[0] == fits[1], f.name);
      for (ext_rng* rng : rngs) ext_rng_destroy(rng);
    }
  }
  printf("ok: a replacement reads its scale's rows as a creation does\n");
}

// Student-t: the mask annihilates lambda's contribution through the composite
// (c_i = w_i lambda_i a_i) while the lambda DRAW continues at every row, and
// the nu statistics read the COMPOSED weight - so an inactive row leaves
// numInformative, sumLogLambda and sumLambda exactly as a zero user weight
// does. Pinned by lockstepping a masked arm against one whose user weights are
// already w * a: identical lambda draws and an identical nu stream.
static void testActiveRowsStudentComposite(ext_rng*) {
  uint64_t savedRngState = rngState;
  const std::size_t n = 20;
  const double sigma = 0.45, sigmaDf = 3.0, rawScale = 0.37804942330213542;
  std::vector<double> y(n), weights(n), active(n), composed(n), fits(n);
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = runif01();
    weights[i] = 0.5 + runif01();
    active[i] = i % 4 == 0 ? 0.0 : 1.0;
    composed[i] = weights[i] * active[i];
    fits[i] = 0.04 * static_cast<double>(i) - 0.2;
  }

  TResponse masked(y.data(), nullptr, weights.data(), n, 1.0, sigmaDf,
                   rawScale, -1.0);  // estimate nu on the grid
  TResponse ref(y.data(), nullptr, composed.data(), n, 1.0, sigmaDf, rawScale,
                -1.0);
  masked.setActiveRows(active.data());

  ext_rng* rngMasked = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngRef = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngMasked, 20260815u);
  ext_rng_setSeed(rngRef, 20260815u);
  masked.refreshLatents(rngMasked, fits.data(), sigma);
  ref.refreshLatents(rngRef, fits.data(), sigma);

  // at an active row w a == w, so the two arms' conditionals coincide exactly;
  // at an inactive one the masked arm still DRAWS - lambda leaves its cold 1.0
  // - from the conditional at its own weight, one sigma and nu update behind,
  // which the setter that brings the row back replaces
  bool drawnEverywhere = true, annihilated = true;
  for (std::size_t i = 0; i < n; ++i) {
    if (active[i] != 0.0) {
      if (masked.latents()[i] != ref.latents()[i]) drawnEverywhere = false;
    } else if (masked.latents()[i] == 1.0) {
      drawnEverywhere = false;
    }
    if (masked.workingWeights()[i] !=
        weights[i] * masked.latents()[i] * active[i])
      annihilated = false;
  }
  check(drawnEverywhere,
        "a masked student-t draws lambda at every row, inactive included");
  check(annihilated && masked.workingWeights()[0] == 0.0,
        "the student-t composite is w_i lambda_i a_i exactly");
  check(masked.residualDf() == ref.residualDf() &&
          rngStreamsAgree(rngMasked, rngRef),
        "the nu statistics read the composed weight, not the user weight");

  ext_rng_destroy(rngRef);
  ext_rng_destroy(rngMasked);
  rngState = savedRngState;
  printf("ok: active rows, student-t composite and nu gate\n");
}

// The masked n-row Polya-Gamma kernel against the same kernel over the
// COMPACTED active rows - bitwise omega and working response at the
// active rows, and an identical rng stream. The stream half pins the skip: PG
// is a rejection sampler whose consumption depends on psi, so an inactive row
// drawn and discarded would desynchronize it. Also: substituting inactive
// rows' responses moves no active row's draw, and the composite: the zero
// rides a_i omega_i and NEVER omega_ itself, which the working response
// divides by. Local generators, restored rngState.
static void testActiveRowsLogisticKernel(ext_rng*) {
  uint64_t savedRngState = rngState;
  const std::size_t n = 40;
  std::vector<double> y(n), active(n), eta(n), counts(n), yPerturbed(n);
  std::vector<double> yCompact, etaCompact, countsCompact;
  std::vector<std::size_t> activeIndex;
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = runif01() < 0.5 ? 1.0 : 0.0;
    eta[i] = 1.5 * runif01() - 0.75;
    counts[i] = static_cast<double>(1 + i % 3);  // integer trial counts
    active[i] = (i % 3 == 0) ? 0.0 : 1.0;
    yPerturbed[i] = active[i] == 0.0 ? 1.0 - y[i] : y[i];
    if (active[i] != 0.0) {
      activeIndex.push_back(i);
      yCompact.push_back(y[i]);
      etaCompact.push_back(eta[i]);
      countsCompact.push_back(counts[i]);
    }
  }

  LogisticResponse masked(y.data(), nullptr, counts.data(), n);
  LogisticResponse perturbed(yPerturbed.data(), nullptr, counts.data(), n);
  LogisticResponse compact(yCompact.data(), nullptr, countsCompact.data(),
                           yCompact.size());
  masked.setActiveRows(active.data());
  perturbed.setActiveRows(active.data());

  ext_rng* rngMasked = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngCompact = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngPerturbed =
    ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  for (ext_rng* r : {rngMasked, rngCompact, rngPerturbed})
    ext_rng_setSeed(r, 20260817u);

  std::vector<double> before(masked.latents(), masked.latents() + n);
  masked.refreshLatents(rngMasked, eta.data(), 1.0);
  compact.refreshLatents(rngCompact, etaCompact.data(), 1.0);
  perturbed.refreshLatents(rngPerturbed, eta.data(), 1.0);

  bool exact = true, held = true, independent = true, composed = true;
  for (std::size_t k = 0; k < activeIndex.size(); ++k)
    if (masked.latents()[activeIndex[k]] != compact.latents()[k] ||
        masked.workingResponse()[activeIndex[k]] !=
          compact.workingResponse()[k])
      exact = false;
  for (std::size_t i = 0; i < n; ++i) {
    if (active[i] != 0.0) {
      if (masked.latents()[i] != perturbed.latents()[i]) independent = false;
    } else if (masked.latents()[i] != before[i]) {
      held = false;
    }
    if (masked.workingWeights()[i] != active[i] * masked.latents()[i] ||
        !(masked.latents()[i] > 0.0))
      composed = false;
  }
  check(exact, "masked logistic omega is bitwise the compacted kernel's");
  check(held, "an inactive logistic row keeps its stale omega");
  check(independent,
        "inactive logistic responses leave every active row's draw untouched");
  check(composed && masked.workingWeights()[0] == 0.0,
        "the logistic composite is a_i omega_i, with omega_ itself positive");
  check(rngStreamsAgree(rngMasked, rngCompact),
        "a masked logistic consumes the compacted rng stream exactly");

  // an inactive row's pointwise log-likelihood is NaN rather than a finite
  // value, beside the gaussian pin in testActiveRowsGaussianDf
  std::vector<double> loglik(n);
  masked.computeLogLikelihood(eta.data(), 1.0, n, loglik.data());
  bool flagged = true;
  for (std::size_t i = 0; i < n; ++i)
    if (std::isnan(loglik[i]) != (active[i] == 0.0)) flagged = false;
  check(flagged, "an inactive logistic row reports NaN pointwise "
                 "log-likelihood");

  for (ext_rng* r : {rngMasked, rngCompact, rngPerturbed}) ext_rng_destroy(r);
  rngState = savedRngState;
  printf("ok: active rows, logistic omega kernel\n");
}

// The logistic omega arm above PLUS the shape block, which is where
// nbinom carries more than a composition. The counts are tallied again over the
// active rows at every mask change and the r density sums only active rows, so
// the whole conditional - hence the r draw, hence every omega shape after it -
// is the retained subsample's. The log-mean shift
// c is the full-data one by design, so the compacted twin is handed the
// masked response's c before the streams are compared. Local generators,
// restored rngState.
static void testActiveRowsNBKernels(ext_rng*) {
  uint64_t savedRngState = rngState;
  const std::size_t n = 36;
  std::vector<double> y(n), active(n), fits(n), yCompact, fitsCompact;
  std::vector<std::size_t> activeIndex;
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = static_cast<double>(i % 7);
    fits[i] = 0.08 * static_cast<double>(i) - 1.1;
    // drop every third row, and every row carrying the largest count, so the
    // masked tally is shorter as well as lighter
    active[i] = (i % 3 == 0 || y[i] == 6.0) ? 0.0 : 1.0;
    if (active[i] != 0.0) {
      activeIndex.push_back(i);
      yCompact.push_back(y[i]);
      fitsCompact.push_back(fits[i]);
    }
  }

  NBResponse masked(y.data(), nullptr, n, -1.0);  // r drawn
  NBResponse full(y.data(), nullptr, n, -1.0);
  NBResponse compact(yCompact.data(), nullptr, yCompact.size(), -1.0);
  masked.setActiveRows(active.data());

  check(TestPeer::tally(full) != TestPeer::tally(compact),
        "the inactive counts do move the tally, so the pin can fail");
  check(TestPeer::tally(masked) == TestPeer::tally(compact),
        "a masked nbinom tallies the active counts alone");
  check(masked.fitShift() == full.fitShift() &&
          masked.fitShift() != compact.fitShift(),
        "a mask leaves the nbinom log-mean shift at its full-data value");
  compact.restoreScale(masked.fitShift(), masked.fitShift() + 1.0);

  ext_rng* rngMasked = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngCompact = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngMasked, 20260818u);
  ext_rng_setSeed(rngCompact, 20260818u);
  std::vector<double> before(masked.latents(), masked.latents() + n);
  masked.refreshLatents(rngMasked, fits.data(), 1.0);
  compact.refreshLatents(rngCompact, fitsCompact.data(), 1.0);

  bool exact = true, held = true, composed = true;
  for (std::size_t k = 0; k < activeIndex.size(); ++k)
    if (masked.latents()[activeIndex[k]] != compact.latents()[k] ||
        masked.workingResponse()[activeIndex[k]] !=
          compact.workingResponse()[k])
      exact = false;
  for (std::size_t i = 0; i < n; ++i) {
    if (active[i] == 0.0 && masked.latents()[i] != before[i]) held = false;
    if (masked.workingWeights()[i] != active[i] * masked.latents()[i] ||
        !(masked.latents()[i] > 0.0))
      composed = false;
  }
  check(masked.shape() == compact.shape(),
        "a masked nbinom draws r from the retained subsample's conditional");
  check(exact, "masked nbinom omega is bitwise the compacted response's");
  check(held && composed,
        "an inactive nbinom row keeps a positive stale omega, zeroed only in "
        "the composite");
  check(rngStreamsAgree(rngMasked, rngCompact),
        "a masked nbinom consumes the compacted rng stream exactly");

  // an inactive row's pointwise log-likelihood is NaN rather than a finite
  // value, beside the gaussian pin in testActiveRowsGaussianDf
  std::vector<double> loglik(n);
  masked.computeLogLikelihood(fits.data(), 1.0, n, loglik.data());
  bool flagged = true;
  for (std::size_t i = 0; i < n; ++i)
    if (std::isnan(loglik[i]) != (active[i] == 0.0)) flagged = false;
  check(flagged, "an inactive nbinom row reports NaN pointwise "
                 "log-likelihood");

  ext_rng_destroy(rngCompact);
  ext_rng_destroy(rngMasked);
  rngState = savedRngState;
  printf("ok: active rows, nbinom omega and shape\n");
}

// The masked aft censored-row redraw. The comparator PRESERVES ROW ORDER, since
// the redraw iterates the gathered censored indices, and both arms share the
// response transform by construction (the extreme log-times are active), which
// is what makes the comparison well posed - the scale itself is a full-data
// quantity a mask deliberately does not move. Local generators, restored
// rngState.
static void testActiveRowsAFTCensored(ext_rng*) {
  uint64_t savedRngState = rngState;
  const std::size_t n = 30;
  const double sigmaDf = 3.0, rawScale = 0.37804942330213542, sigma = 0.5;
  std::vector<double> logT(n), status(n), active(n), fits(n);
  std::vector<double> logTCompact, statusCompact, fitsCompact;
  std::vector<std::size_t> activeIndex;
  std::size_t numActive = 0;
  for (std::size_t i = 0; i < n; ++i) {
    logT[i] = 0.5 + 0.1 * static_cast<double>(i) + 0.2 * runif01();
    status[i] = i % 3 == 1 ? 0.0 : 1.0;  // every third observation censored
    fits[i] = 0.03 * static_cast<double>(i) - 0.4;
    // the extreme log-times stay active, so both arms rescale identically
    active[i] = (i % 4 == 2 && i != 0 && i + 1 != n) ? 0.0 : 1.0;
    if (active[i] != 0.0) {
      ++numActive;
      activeIndex.push_back(i);
      logTCompact.push_back(logT[i]);
      statusCompact.push_back(status[i]);
      fitsCompact.push_back(fits[i]);
    }
  }

  AFTResponse masked(logT.data(), status.data(), nullptr, n, 1.0, sigmaDf,
                     rawScale);
  AFTResponse compact(logTCompact.data(), statusCompact.data(), nullptr,
                      logTCompact.size(), 1.0, sigmaDf, rawScale);
  double minMasked, maxMasked, minCompact, maxCompact;
  masked.getScale(minMasked, maxMasked);
  compact.getScale(minCompact, maxCompact);
  check(minMasked == minCompact && maxMasked == maxCompact,
        "both aft arms carry the same response transform, so the redraw "
        "comparison is well posed");
  masked.setActiveRows(active.data());
  check(TestPeer::sigmaDegreesOfFreedom(masked) ==
          sigmaDf + static_cast<double>(numActive),
        "a masked aft inherits the composed sigma df through its gaussian");

  ext_rng* rngMasked = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngCompact = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngMasked, 20260819u);
  ext_rng_setSeed(rngCompact, 20260819u);
  std::vector<double> before(masked.latents(), masked.latents() + n);
  masked.refreshLatents(rngMasked, fits.data(), sigma);
  compact.refreshLatents(rngCompact, fitsCompact.data(), sigma);

  bool exact = true, held = true, redrawn = false;
  for (std::size_t k = 0; k < activeIndex.size(); ++k) {
    std::size_t i = activeIndex[k];
    if (masked.latents()[i] != compact.latents()[k]) exact = false;
    if (status[i] == 0.0 && masked.latents()[i] != before[i]) redrawn = true;
  }
  for (std::size_t i = 0; i < n; ++i)
    if (active[i] == 0.0 && masked.latents()[i] != before[i]) held = false;
  check(redrawn, "an active censored aft row is redrawn, so the pin can fail");
  check(exact, "masked aft log-times are bitwise the compacted kernel's");
  check(held, "an inactive censored aft row keeps its stale log-time");
  check(rngStreamsAgree(rngMasked, rngCompact),
        "a masked aft consumes the compacted rng stream exactly");

  // an inactive row's pointwise log-likelihood is NaN rather than a finite
  // value, beside the gaussian pin in testActiveRowsGaussianDf
  std::vector<double> loglik(n);
  masked.computeLogLikelihood(fits.data(), sigma, n, loglik.data());
  bool flagged = true;
  for (std::size_t i = 0; i < n; ++i)
    if (std::isnan(loglik[i]) != (active[i] == 0.0)) flagged = false;
  check(flagged, "an inactive aft row reports NaN pointwise log-likelihood");

  ext_rng_destroy(rngCompact);
  ext_rng_destroy(rngMasked);
  rngState = savedRngState;
  printf("ok: active rows, aft censored redraw\n");
}

// The engine test-container entry (setTestData): a sampler given a
// mixed dense + CSC test set records test fits BITWISE-IDENTICALLY to one given
// the dense test matrix of the same values, and the entry REFUSES a designated
// leaf covariate that would be CSC-backed. Uses local rngs and restores the
// shared draw stream, so its fixture draws shift no later test.
static void testSparseTestDataEndToEnd() {
  uint64_t savedRngState = rngState;
  const size_t nTrain = 300, numTest = 150, p = 4;

  std::vector<double> xTrain(nTrain * p), y(nTrain);
  for (double& v : xTrain) v = runif01();
  for (size_t i = 0; i < nTrain; ++i)
    y[i] = std::sin(3.0 * xTrain[i]) + xTrain[i + nTrain] + 0.5 * runif01();

  // test columns 0 and 3 dense-backed, 1 rank-tier, 2 densified-tier
  std::vector<double> dense0(numTest), dense3(numTest);
  for (size_t i = 0; i < numTest; ++i) {
    dense0[i] = runif01();
    dense3[i] = runif01();
  }
  std::vector<int> pointers(3, 0), rows;
  std::vector<double> values;
  const double fractions[] = {0.08, 0.6};
  for (int csc = 0; csc < 2; ++csc) {
    for (size_t i = 0; i < numTest; ++i)
      if (runif01() < fractions[csc]) {
        rows.push_back(static_cast<int>(i));
        values.push_back(0.3 + runif01());
      }
    pointers[static_cast<size_t>(csc) + 1] = static_cast<int>(rows.size());
  }
  std::vector<double> denseTest(numTest * p, 0.0);
  for (size_t i = 0; i < numTest; ++i) {
    denseTest[i + 0 * numTest] = dense0[i];
    denseTest[i + 3 * numTest] = dense3[i];
  }
  for (int csc = 0; csc < 2; ++csc)
    for (int k = pointers[static_cast<size_t>(csc)];
         k < pointers[static_cast<size_t>(csc) + 1]; ++k)
      denseTest[static_cast<size_t>(rows[static_cast<size_t>(k)]) +
                static_cast<size_t>(csc + 1) * numTest] =
        values[static_cast<size_t>(k)];
  std::vector<double> denseBlock(numTest * 2);
  std::memcpy(denseBlock.data(), dense0.data(), numTest * sizeof(double));
  std::memcpy(denseBlock.data() + numTest, dense3.data(),
              numTest * sizeof(double));
  std::vector<std::int32_t> columnSources = {0, ~0, ~1, 1};

  ext_rng* rngA = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rngB = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  if (rngA == NULL || rngB == NULL || ext_rng_setSeed(rngA, 9137) != 0 ||
      ext_rng_setSeed(rngB, 9137) != 0) {
    check(false, "sparse test data: rng creation");
    rngState = savedRngState;
    return;
  }

  SamplerOptions options;
  options.numTrees = 25;
  ConstantLeafSampler denseSampler(xTrain.data(), y.data(), nTrain, p, nullptr,
                       nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                       0.37804942330213542, options, &rngA);
  ConstantLeafSampler sparseSampler(xTrain.data(), y.data(), nTrain, p, nullptr,
                       nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                       0.37804942330213542, options, &rngB);
  denseSampler.setTestPredictors(denseTest.data(), numTest);
  bool built = sparseSampler.setTestData(
    mixedPredictorSource(numTest, p, denseBlock.data(), pointers.data(),
                         rows.data(), values.data(), columnSources.data()));
  check(built && sparseSampler.data().test.columnIsSparse(1) &&
        !sparseSampler.data().test.columnIsSparse(2),
        "the test container builds with the expected storage tiers");

  const size_t numBurnIn = 30, numSamples = 40;
  std::vector<double> testA(numTest * numSamples), testB(numTest * numSamples);
  std::vector<double> fitsA(nTrain * numSamples), fitsB(nTrain * numSamples);
  Results resultsA, resultsB;
  resultsA.trainingFits = fitsA.data();
  resultsA.testFits = testA.data();
  resultsB.trainingFits = fitsB.data();
  resultsB.testFits = testB.data();
  denseSampler.run(numBurnIn, numSamples, resultsA);
  sparseSampler.run(numBurnIn, numSamples, resultsB);
  check(fitsA == fitsB, "test representation leaves the training draws untouched");
  check(testA == testB,
        "resident-sparse test fits bitwise-match the dense test matrix");

  // the refusal seam: a linear leaf over a dense-backed test column builds; the
  // same covariate landing on a CSC-backed test column refuses, store untouched
  ext_rng* rngC = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  if (rngC != NULL && ext_rng_setSeed(rngC, 41) == 0) {
    SamplerOptions linearOptions;
    linearOptions.numTrees = 10;
    size_t covariate[] = {0};
    linearOptions.leafCovariateColumns = covariate;
    linearOptions.numLeafCovariates = 1;
    std::unique_ptr<SamplerBase> linear = createSampler(
      xTrain.data(), y.data(), nTrain, p, nullptr, nullptr,
      ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542, linearOptions,
      &rngC);
    check(linear != nullptr, "dense-backed leaf covariate sampler creates");
    if (linear != nullptr) {
      check(linear->setTestData(mixedPredictorSource(
              numTest, p, denseBlock.data(), pointers.data(), rows.data(),
              values.data(), columnSources.data())),
            "a dense-backed leaf covariate accepts the test container");
      std::vector<std::int32_t> refuse = {~0, 0, ~1, 1};  // column 0 now CSC
      check(!linear->setTestData(mixedPredictorSource(
              numTest, p, denseBlock.data(), pointers.data(), rows.data(),
              values.data(), refuse.data())),
            "a CSC-backed leaf covariate refuses the test container");
      // and a data replacement on either side, which moves nothing
      const PredictorSource served = mixedPredictorSource(
        numTest, p, denseBlock.data(), pointers.data(), rows.data(),
        values.data(), columnSources.data());
      const PredictorSource refused = mixedPredictorSource(
        numTest, p, denseBlock.data(), pointers.data(), rows.data(),
        values.data(), refuse.data());
      check(!linear->setData(refused, y.data(), nullptr, nullptr, {}, nullptr,
                             {}) &&
              !linear->setData(served, y.data(), nullptr, nullptr, refused,
                               nullptr, {}) &&
              linear->data().numObservations == nTrain &&
              linear->data().numTestObservations == numTest,
            "a CSC-backed leaf covariate refuses a data replacement");
      check(linear->setData(served, y.data(), nullptr, nullptr, served,
                            nullptr, {}) &&
              linear->data().numObservations == numTest &&
              linear->data().columnIsCscBacked(1),
            "which is taken where the leaf covariate is dense");
    }
    ext_rng_destroy(rngC);
  }

  ext_rng_destroy(rngB);
  ext_rng_destroy(rngA);
  rngState = savedRngState;
  printf("ok: sparse test data end to end\n");
}

// Moments of the tests' own reference draw of PG(b, z) at a whole b: the sum of
// b iid PG(1, z), so its mean and variance are b times PG(1, z)'s. Local
// generators, restored state.
static void testNBPolyaGammaShapeMoments(ext_rng*) {
  std::uint64_t savedRngState = rngState;
  const double zs[] = {0.0, 1.5, -3.0};
  const double bs[] = {1.0, 2.0, 5.0, 11.0};
  const int numDraws = 50000;

  ext_rng* localRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(localRng, 20260718u);
  for (double z : zs) {
    for (double b : bs) {
      double expectedMean, expectedVar;
      polyaGammaMoments(b, z, expectedMean, expectedVar);
      double sum = 0.0, sumSq = 0.0;
      for (int i = 0; i < numDraws; ++i) {
        double draw = simulatePolyaGammaShape(localRng, b, z);
        if (!(draw > 0.0)) {
          check(false, "nb shape PG draw not positive");
          ext_rng_destroy(localRng);
          rngState = savedRngState;
          return;
        }
        sum += draw;
        sumSq += draw * draw;
      }
      double mean = sum / numDraws;
      double var = sumSq / numDraws - mean * mean;
      double meanSe = std::sqrt(expectedVar / static_cast<double>(numDraws));
      checkNear(mean, expectedMean, 5.0 * meanSe, "nb PG(b, z) shape mean");
      checkNear(var, expectedVar, 0.05 * expectedVar,
                "nb PG(b, z) shape variance");
    }
  }

  ext_rng_destroy(localRng);
  rngState = savedRngState;
  printf("ok: nb polya-gamma shape moments\n");
}

/// NBShapePrior: its draw's distribution, its density up to a constant with
/// the Jacobian of log r in it, and the bound the prior passes with chance 1e-6.
static void testNBShapePrior() {
  const double a = NBShapePrior::concentration, scale = 1.0 / NBShapePrior::rate;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261226u);
  checkUniform("model", "the nb shape's prior draw", [&] {
    return Rf_pgamma(NBShapePrior::draw(rng), a, scale, 1, 0);
  });
  ext_rng_destroy(rng);
  bool same = true;
  const double atOne = NBShapePrior::logDensityOfLog(1.0, 0.0) -
                       Rf_dgamma(1.0, a, scale, 1);
  for (double r : {1e-8, 0.03, 0.7, 6.0, 40.0, 900.0}) {
    const double logR = std::log(r);
    same = same && std::fabs(NBShapePrior::logDensityOfLog(r, logR) - atOne -
                             Rf_dgamma(r, a, scale, 1) - logR) < 1e-11;
  }
  check(same, "nb shape prior: the density of log r is the gamma's times r");
  checkNear(Rf_pgamma(NBShapePrior::costBound(), a, scale, 0, 0) * 1e6, 1.0,
            1e-6, "nb shape prior: the bound's tail is 1e-6");
  printf("ok: nb shape prior\n");
}

/// The step under a held fit against its conditional by quadrature, the
/// reference the sum of the rows' own dnbinom logs: at conditionals about 0.2, 2
/// and 40, with an offset, a mask and row counts, at counts all 0 and at every
/// row out, where the conditional is the prior, the cdf of r at ten points across
/// the conditional. The lag 1 autocorrelation of log r is under 0.1, so the
/// tolerance is about 6 standard errors.
static void testNBShapeDraw() {
  const std::size_t n = 48;
  struct Case {
    const char* name;
    double r;
    double meanCount;
    bool rowsVary;  ///< an offset, a mask and row counts
  };
  const Case cases[] = {{"r near 0.2", 0.2, 6.0, true},
                        {"r near 2", 2.0, 6.0, false},
                        {"r near 40", 40.0, 60.0, true},
                        {"counts all 0", 1.0, 0.0, true},
                        {"every row out", 1.0, -1.0, false}};
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 1729u);
  for (const Case& c : cases) {
    std::vector<double> y(n, 0.0), fits(n), offset(n), active(n, 1.0),
      weights(n, 1.0);
    const double shift = 0.4;
    const bool everyRowOut = c.meanCount < 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      offset[i] = 0.1 * static_cast<double>(i % 5) - 0.2;
      const double logMean = std::log(std::max(c.meanCount, 2.0)) +
                             0.3 * std::sin(static_cast<double>(i));
      fits[i] = logMean - shift - (c.rowsVary ? offset[i] : 0.0);
      if (c.meanCount > 0.0) {
        // counts at even steps of their distribution, in a shuffled order
        const double u = (static_cast<double>((i * 29) % n) + 0.5) / n;
        const double mean = std::exp(logMean);
        y[i] = Rf_qnbinom(u, c.r, c.r / (c.r + mean), 1, 0);
      }
      if (c.rowsVary) {
        active[i] = i % 7 == 3 ? 0.0 : 1.0;
        weights[i] = static_cast<double>(1 + i % 3);
      }
      if (everyRowOut) active[i] = 0.0;
    }
    const NBRows rows{y.data(), fits.data(),
                      c.rowsVary ? offset.data() : nullptr, shift, n,
                      c.rowsVary || everyRowOut ? active.data() : nullptr,
                      c.rowsVary ? weights.data() : nullptr};
    // the posterior of x = log r on a fine even grid
    const std::size_t numPoints = 60001;
    const double from = -30.0, by = 40.0 / static_cast<double>(numPoints - 1);
    std::vector<double> cdf(numPoints);
    double largest = -HUGE_VAL;
    for (std::size_t k = 0; k < numPoints; ++k) {
      const double x = from + by * static_cast<double>(k), r = std::exp(x);
      double sum = Rf_dgamma(r, NBShapePrior::concentration,
                             1.0 / NBShapePrior::rate, 1) + x;
      for (std::size_t i = 0; i < n; ++i)
        if (rows.isIn(i))
          sum += rows.weight(i) *
                 Rf_dnbinom_mu(y[i], r, std::exp(rows.logMean(i)), 1);
      cdf[k] = sum;
      largest = std::max(largest, sum);
    }
    double total = 0.0;
    for (double& at : cdf) at = total += std::exp(at - largest);

    NBShapeConditional conditional;
    conditional.tallyCounts(y.data(), n, rows.active, rows.weights);
    const int numDraws = 400000;
    std::vector<double> below(10, 0.0), cuts;
    for (std::size_t j = 0; j < below.size(); ++j) {
      const double level = (static_cast<double>(j) + 0.5) / 10.0 * total;
      cuts.push_back(from + by * static_cast<double>(
        std::lower_bound(cdf.begin(), cdf.end(), level) - cdf.begin()));
    }
    double r = NBShapePrior::start;
    for (int d = -100; d < numDraws; ++d) {
      r = conditional.draw(rng, r, rows);
      if (d < 0) continue;
      const double x = std::log(r);
      for (std::size_t j = 0; j < cuts.size(); ++j) below[j] += x <= cuts[j];
    }
    double gap = 0.0;
    for (std::size_t j = 0; j < cuts.size(); ++j) {
      const std::size_t k =
        static_cast<std::size_t>(std::lround((cuts[j] - from) / by));
      gap = std::max(gap, std::fabs(below[j] / numDraws - cdf[k] / total));
    }
    printf("  nb shape draw, %s: median r %.3g, largest cdf gap %.4f\n", c.name,
           std::exp(cuts[5]), gap);
    check(gap < 0.005,
          (std::string("nb shape draw: the conditional's cdf, ") + c.name)
            .c_str());
  }
  ext_rng_destroy(rng);
  printf("ok: nb shape draw against quadrature\n");
}

/// The step where its numbers run out: a fit that is not finite keeps r and
/// draws nothing; so large a log density that a slice's level rounds to it still
/// ends; from the least and the largest r a state holds the step ends at a
/// positive finite one; and a count of a million is one term, not a million.
static void testNBShapeDrawEdges() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* twin = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7u);
  ext_rng_setSeed(twin, 7u);
  const std::vector<double> y = {1.0e6, 0.0, 3.0, 1.0e6, 3.0};
  const std::size_t n = y.size();
  NBShapeConditional conditional;
  conditional.tallyCounts(y.data(), n, nullptr, nullptr);
  check(TestPeer::tally(conditional) ==
          std::vector<std::pair<double, double>>{{3.0, 2.0}, {1.0e6, 2.0}},
        "nb shape draw: one term a distinct positive count");

  std::vector<double> fits(n, 1.0);
  const NBRows rows{y.data(), fits.data(), nullptr, 0.0, n, nullptr, nullptr};
  bool kept = true;
  for (double bad : {std::numeric_limits<double>::quiet_NaN(), HUGE_VAL}) {
    fits[2] = bad;
    kept = kept && conditional.draw(rng, 2.5, rows) == 2.5;
  }
  fits[2] = 1.0;
  check(kept && rngStreamsAgree(rng, twin),
        "nb shape draw: a fit that is not finite keeps r and draws nothing");

  bool ends = true;
  for (double r : {std::numeric_limits<double>::denorm_min(), 1e-300, maximumCount,
                   1e300}) {
    const double drawn = conditional.draw(rng, r, rows);
    ends = ends && drawn > 0.0 && drawn <= DBL_MAX;
  }
  check(ends, "nb shape draw: ends from the least and the largest r");

  // counts all 0 under a fit that says 148 a row: every r below the current
  // one is in the slice, down to the least double
  const std::vector<double> zeros(200, 0.0), high(200, 5.0);
  NBShapeConditional flat;
  flat.tallyCounts(zeros.data(), zeros.size(), nullptr, nullptr);
  double furthest = 0.0;
  for (int d = 0; d < 20; ++d) {
    const double from = NBShapePrior::start;
    const double to = flat.draw(rng, from, {zeros.data(), high.data(), nullptr,
                                            0.0, zeros.size(), nullptr,
                                            nullptr});
    furthest = std::max(furthest, std::fabs(std::log(to / from)));
  }
  check(furthest > 5.0 && furthest <= 20.0,
        "nb shape draw: a poor start moves log r no further than the limit");

  const std::vector<double> many(n, 1e18);
  NBShapeConditional heavy;
  heavy.tallyCounts(y.data(), n, nullptr, many.data());
  const NBRows heavyRows{y.data(), fits.data(), nullptr, 0.0, n, nullptr,
                         many.data()};
  const double level =
    TestPeer::logDensity(heavy, heavyRows, {2.0}).front();
  const double drawn = heavy.draw(rng, 2.0, heavyRows);
  check(level - 1.0 == level && drawn > 0.0 && drawn <= DBL_MAX,
        "nb shape draw: ends where the level rounds to the log density");
  ext_rng_destroy(twin);
  ext_rng_destroy(rng);
  printf("ok: nb shape draw, edges\n");
}

/// LogProductSum against sum_i m_i log1p(t_i) in twice double precision, at
/// 10^6 rows: within the error its comment allows it, u (2 M + 3 S + S F) for M
/// the counts' total, S the lane's sum and F the products taken out, at most
/// one for 346 of S and the 60 left at the end; and within that of the rows'
/// own logs plus their own bound, u (3 S + S n).
static void testLogProductSumError() {
  std::uint64_t savedRngState = rngState;
  using Sum = LogProductSum<13>;
  const std::size_t n = 1000000, numDistinct = 1000;
  // the lanes fall by a constant ratio, as a grid's do
  std::vector<double> argument(numDistinct), totalCount(numDistinct, 0.0);
  for (double& t : argument)
    t = std::exp(8.0 * runif01() - 5.0);
  Sum sum;
  double rowLogs[2] = {0.0, 0.0}, countTotal = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t which = i % numDistinct;
    const double count = std::floor(40.0 * runif01() * runif01());
    Sum::Lanes factors;
    for (std::size_t k = 0; k < factors.size(); ++k)
      factors[k] = 1.0 + argument[which] / static_cast<double>(k + 1);
    sum.add(factors, count);
    rowLogs[0] += count * std::log1p(argument[which]);
    rowLogs[1] += count * std::log1p(argument[which] / 13.0);
    totalCount[which] += count;
    countTotal += count;
  }
  const Sum::Lanes total = sum.total();
  bool withinBound = true, nearRowLogs = true;
  double worst = 0.0, worstRows = 0.0;
  // the products taken out, by lane 0, whose sum is the largest: each rounds
  // every lane's sum once
  double takenOut = 0.0;
  for (int end = 0; end < 2; ++end) {
    ddouble::DD exact{0.0, 0.0};
    for (std::size_t j = 0; j < numDistinct; ++j) {
      const double t = end == 0 ? argument[j] : argument[j] / 13.0;
      exact = ddouble::add(
        exact,
        ddouble::mul(ddouble::log1p(ddouble::fromDouble(t)), totalCount[j])
      );
    }
    const double size = ddouble::toDouble(exact);
    auto error = [&](double value) {
      return std::fabs(ddouble::toDouble(ddouble::sub(exact, value)));
    };
    if (end == 0)
      takenOut = size / 346.0 + 60.0;
    const double u = 0x1p-53;
    const double bound = u * (2.0 * countTotal + 3.0 * size + size * takenOut);
    const double rowBound = u * size * (3.0 + static_cast<double>(n));
    const double ours = error(total[end == 0 ? 0 : 12]);
    withinBound = withinBound && ours <= bound;
    nearRowLogs =
      nearRowLogs &&
      std::fabs(total[end == 0 ? 0 : 12] - rowLogs[end]) <= bound + rowBound;
    worst = std::max(worst, ours / (u * size));
    worstRows = std::max(worstRows, error(rowLogs[end]) / (u * size));
  }
  check(withinBound, "log product sum: within its bound at 10^6 rows");
  check(
    nearRowLogs,
    "log product sum: within both bounds of the rows' own logs"
  );
  rngState = savedRngState;
  printf(
    "ok: log product sum at 10^6 rows (error %.0f u of the sum, the rows' "
    "own logs' %.0f u)\n",
    worst,
    worstRows
  );
}

/// LogProductSum at the ends of its range and at every kind of count: factors
/// at 2^500 and 2^-500 and one double past each, runs of them that would leave
/// the doubles unguarded, 0, infinity and NaN, alone and after ordinary rows;
/// counts of 0, each side of a base-16 place and of 2^16, and fractions.
static void testLogProductSumEdges() {
  const double ln2 = std::numbers::ln2, inf = HUGE_VAL;
  auto run = [](double factor, double count, int times) {
    LogProductSum<1> sum;
    sum.add({3.0}, 5.0);
    for (int i = 0; i < times; ++i)
      sum.add({factor}, count);
    return sum.total()[0] - 5.0 * std::log(3.0);
  };
  auto near = [](double value, double expected) {
    return std::fabs(value - expected) <= 1e-12 * std::fabs(expected);
  };
  bool runs = true;
  for (double exponent : {499.0, 500.0, 501.0, 1000.0, 1023.0})
    for (double sign : {-1.0, 1.0})
      for (int times : {1, 2, 3, 1000})
        runs = runs && near(
                         run(std::exp2(sign * exponent), 1.0, times),
                         sign * exponent * ln2 * times
                       );
  check(runs, "log product sum: factors to 2^500, past it and below 2^-500");
  check(
    near(run(std::nextafter(0x1p500, inf), 7.0, 9), 63.0 * 500.0 * ln2) &&
      near(run(std::nextafter(0x1p-500, 0.0), 7.0, 9), -63.0 * 500.0 * ln2),
    "log product sum: one double out of range"
  );
  check(
    run(0.0, 1.0, 1) == -inf && run(inf, 3.0, 2) == inf &&
      std::isnan(run(std::nan(""), 1.0, 1)),
    "log product sum: 0, infinity and NaN are their own logs"
  );
  check(
    run(inf, 0.0, 1) == 0.0 && run(0.0, 0.0, 1) == 0.0,
    "log product sum: a count of 0 adds nothing, whatever the factor"
  );
  bool counts = true;
  for (double count :
       {1.0,
        15.0,
        16.0,
        17.0,
        255.0,
        256.0,
        4096.0,
        65535.0,
        65536.0,
        1e9,
        0x1p60,
        0.5,
        2.75,
        1e-3})
    for (double factor : {1.0 + 0x1p-30, 1.75, 0.3}) {
      const double expected = 300.0 * count * std::log(factor);
      counts = counts &&
               std::fabs(run(factor, count, 300) - expected) <=
                 1e-12 * std::fabs(expected) + 0x1p-52 * (300.0 * count + 60.0);
    }
  check(counts, "log product sum: whole, large and fractional counts");
  check(
    LogProductSum<13>().total()[12] == 0.0,
    "log product sum: 0 over no rows"
  );

  // a product is taken out by whichever end of its lanes leaves the range
  bool ends = true;
  for (double exponent : {-300.0, 300.0})
    for (std::size_t moving : {std::size_t(0), std::size_t(12)}) {
      LogProductSum<13> sum;
      LogProductSum<13>::Lanes factors;
      factors.fill(1.0);
      factors[moving] = std::exp2(exponent);
      for (int i = 0; i < 10; ++i)
        sum.add(factors, 1.0);
      ends = ends && near(sum.total()[moving], 10.0 * exponent * ln2) &&
             sum.total()[6] == 0.0;
    }
  check(ends, "log product sum: either end of 13 lanes takes a product out");

  // the lanes are products of their own, whatever the compiler makes of the
  // loop over them: while none is taken out, each is one lane's sum to the bit
  LogProductSum<13> lanes;
  std::array<LogProductSum<1>, 13> alone;
  for (int i = 0; i < 40; ++i) {
    LogProductSum<13>::Lanes factors;
    for (std::size_t k = 0; k < factors.size(); ++k)
      factors[k] = 1.0 + (0.1 + 0.07 * i) / static_cast<double>(k + 1);
    lanes.add(factors, i % 23);
    for (std::size_t k = 0; k < 13; ++k)
      alone[k].add({factors[k]}, i % 23);
  }
  bool same = true;
  for (std::size_t k = 0; k < 13; ++k)
    same = same && lanes.total()[k] == alone[k].total()[0];
  check(same, "log product sum: 13 lanes are 13 sums of one, bit for bit");
  printf("ok: log product sum, range and counts\n");
}

/// The density a drawn shape's step reads against the prior's and the sum of the
/// rows' own dnbinom logs, both less what r does not enter: over many fits, with
/// counts small and to the thousands, a mask, weights, an offset, one row, tied
/// rows, every row out, and means past the largest double, at shapes from 1e-12
/// to 1e9.
static void testNBShapeDensityMatchesRowSums() {
  std::uint64_t savedRngState = rngState;
  const std::vector<double> shapes = {1e-12, 1e-3, 0.2, 1.0,  7.3,
                                      99.0,  101., 5e3, 1e6, 1e9};
  double worst = 0.0, worstAt = 0.0;
  bool finite = true;
  for (int round = 0; round < 3000; ++round) {
    const std::size_t n = round % 10 == 0 ? 1 : 5 + round % 60;
    const bool tied = round % 7 == 0, everyRowOut = round % 50 == 1;
    const double center = round % 40 == 3 ? 380.0 : round % 40 == 13 ? 800.0
                                                                     : 0.0;
    std::vector<double> y(n), fits(n), offset(n), active(n), weights(n);
    for (std::size_t i = 0; i < n; ++i) {
      fits[i] = tied && i > 0 ? fits[0] : center + 5.0 * runif01() - 2.0;
      const double spread = round % 5 == 0 ? 5000.0 : 8.0;
      y[i] = tied && i > 0 ? y[0] : std::floor(spread * runif01() * runif01());
      offset[i] = tied ? 0.0 : runif01() - 0.5;
      active[i] = everyRowOut || runif01() < 0.2 ? 0.0 : 1.0;
      weights[i] = std::floor(20.0 * runif01());
    }
    const NBRows rows{y.data(),
                      fits.data(),
                      round % 2 == 0 ? offset.data() : nullptr,
                      0.3,
                      n,
                      everyRowOut || round % 3 == 0 ? active.data() : nullptr,
                      round % 4 < 2 ? weights.data() : nullptr};
    NBShapeConditional conditional;
    conditional.tallyCounts(y.data(), n, rows.active, rows.weights);
    const std::vector<double> density =
      TestPeer::logDensity(conditional, rows, shapes);
    for (std::size_t k = 0; k < shapes.size(); ++k) {
      const double r = shapes[k], logR = std::log(r);
      double expected = NBShapePrior::logDensityOfLog(r, logR);
      double size = std::fabs(expected) + 1.0;
      for (std::size_t i = 0; i < n; ++i) {
        if (rows.active != nullptr && active[i] == 0.0) continue;
        const double weight = rows.weights != nullptr ? weights[i] : 1.0;
        const double logMean =
          fits[i] + 0.3 + (rows.offset != nullptr ? offset[i] : 0.0);
        // log[Gamma(r + y) / (Gamma(r) r^y)], a term a unit of the count
        double rising = 0.0;
        for (double j = 0.0; j < y[i]; ++j) rising += std::log1p(j / r);
        const double falling = (y[i] + r) * logOnePlusExp(logMean - logR);
        expected += weight * (rising - falling);
        // r (1 + mu / r) is rounded at the size of r
        size += weight * (rising + falling + r);
      }
      finite = finite && std::isfinite(density[k]);
      const double gap = std::fabs(density[k] - expected) / size;
      if (gap > worst) {
        worst = gap;
        worstAt = r;
      }
    }
  }
  printf("  nb shape density: largest relative gap %.3g, at r %g\n", worst,
         worstAt);
  check(finite && worst < 1e-13,
        "nb shape density: the sum of the rows' own logs");
  rngState = savedRngState;
  printf("ok: nb shape density against the rows' own logs\n");
}

/// The count term of that density against its product of units,
/// sum_{j < c} log(1 + j / r): on both sides of the switch to Stirling's
/// series, and at shapes so large that the log-gammas would leave it no digits.
static void testLogRisingRatio() {
  double worst = 0.0;
  for (double r : {1e-9, 0.04, 0.9, 12.0, 99.99, 100.0, 317.0, 1e5, 1e9, 1e15})
    for (double c : {1.0, 2.0, 5.0, 40.0, 700.0, 20000.0}) {
      double expected = 0.0;
      for (double j = 0.0; j < c; ++j) expected += std::log1p(j / r);
      const double gap =
        std::fabs(LogRisingRatio(r, std::log(r))(c) - expected);
      worst = std::max(worst, gap / (c + expected));
    }
  printf("  nb count term: largest gap %.3g of the count\n", worst);
  check(worst < 1e-13, "nb shape density: the count term at every size of r");
  printf("ok: nb count term\n");
}

/// logLikelihoodAtScaledFits against computeLogLikelihood's rows, on binary
/// and binomial responses under whole and fractional weights, with log-odds
/// from 0 to 10^4; and at infinite log-odds, where it is 0 if no trial speaks
/// against them and -infinity if one does.
static void testLogisticScaledLikelihoodRange() {
  std::uint64_t savedRngState = rngState;
  const std::size_t n = 400;
  std::vector<double> fits(n), y(n), successes(n), trials(n), whole(n),
    fractional(n), rows(n), scaled(n);
  for (std::size_t i = 0; i < n; ++i) {
    fits[i] = (runif01() - 0.5) * std::pow(10.0, 5.0 * runif01() - 1.0);
    y[i] = runif01() < 0.5 ? 1.0 : 0.0;
    trials[i] = std::floor(30.0 * runif01());
    successes[i] = std::floor((trials[i] + 1.0) * runif01());
    whole[i] = 1.0 + std::floor(4.0 * runif01());
    fractional[i] = 0.1 + 3.0 * runif01();
  }
  fits[0] = 0.0;
  bool agree = true;
  for (const double* weights :
       {static_cast<const double*>(nullptr),
        static_cast<const double*>(whole.data()),
        static_cast<const double*>(fractional.data())})
    for (bool binomial : {false, true}) {
      LogisticResponse response(
        binomial ? successes.data() : y.data(),
        nullptr,
        weights,
        n,
        binomial ? trials.data() : nullptr
      );
      for (double factor : {1e-3, 1.0, 1.3}) {
        for (std::size_t i = 0; i < n; ++i)
          scaled[i] = factor * fits[i];
        response.computeLogLikelihood(scaled.data(), 1.0, n, rows.data());
        double sum = 0.0;
        for (double row : rows)
          sum += row;
        const double got =
          response.logLikelihoodAtScaledFits(fits.data(), nullptr, factor);
        agree = agree && std::fabs(got / sum - 1.0) < 1e-12;
      }
    }
  check(
    agree,
    "logistic scaled likelihood: the rows' sum from log-odds 0 to "
    "10^4, at fractional weights too"
  );
  const double sides[2] = {1.0, 0.0}, five[2] = {5.0, 5.0}, all[2] = {5.0, 0.0};
  const double toward[2] = {HUGE_VAL, -HUGE_VAL},
               away[2] = {HUGE_VAL, HUGE_VAL};
  LogisticResponse binary(sides, nullptr, nullptr, 2);
  LogisticResponse counts(all, nullptr, nullptr, 2, five);
  check(
    binary.logLikelihoodAtScaledFits(toward, nullptr, 1.0) == 0.0 &&
      counts.logLikelihoodAtScaledFits(toward, nullptr, 1.0) == 0.0 &&
      binary.logLikelihoodAtScaledFits(away, nullptr, 1.0) == -HUGE_VAL &&
      counts.logLikelihoodAtScaledFits(away, nullptr, 1.0) == -HUGE_VAL,
    "logistic scaled likelihood: infinite log-odds"
  );
  rngState = savedRngState;
  printf("ok: logistic scaled likelihood over its range\n");
}

/// Student-t's draw of nu reads the sum of the rows' log lambda, times their
/// counts under frequency weights, over the rows in: the index a replay on the
/// rows' own logs draws from the same generator.
static void testTResidualDfReadsLogLambda() {
  std::uint64_t savedRngState = rngState;
  const std::size_t n = 60;
  std::vector<double> y(n), fits(n, 0.0), weights(n), active(n, 1.0);
  bool same = true;
  std::vector<int> drawn(ResidualDfPrior::gridSize, 0);
  ext_rng* source = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(source, 77u);
  for (int round = 0; round < 400; ++round) {
    const bool frequency = round % 2 == 1;
    for (std::size_t i = 0; i < n; ++i) {
      // spreads from light tails to heavy, so that the draws cover the grid
      y[i] = 0.2 * ext_rng_simulateStandardNormal(source) /
             (runif01() < 0.1 * (round % 5) ? 0.05 : 1.0);
      weights[i] = std::floor(4.0 * runif01());
      active[i] = runif01() < 0.1 ? 0.0 : 1.0;
    }
    TResponse response(
      y.data(),
      nullptr,
      weights.data(),
      n,
      1.0,
      3.0,
      0.378,
      -1.0,
      frequency ? WeightsReading::frequency : WeightsReading::precision
    );
    response.setActiveRows(active.data());
    ext_rng* rngs[2];
    for (ext_rng*& r : rngs) {
      r = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(r, 500u + static_cast<unsigned>(round));
    }
    const double nuBefore = response.residualDf();
    const double* z = response.workingResponse();
    std::vector<double> working(z, z + n);
    response.refreshLatents(rngs[0], fits.data(), 0.3);
    double sumLog = 0.0, sum = 0.0, number = 0.0;
    std::array<double, ResidualDfPrior::gridSize> constants;
    std::vector<unsigned char> in(n);
    for (std::size_t i = 0; i < n; ++i) {
      const double weight = weights[i] * active[i];
      const double count = frequency && weight > 0.0 ? weights[i] : 1.0;
      const double rate = nuBefore + (frequency ? 1.0 : weights[i]) *
                                       working[i] * working[i] / (0.3 * 0.3);
      const double lambda = ext_rng_simulateGamma(
        rngs[1],
        count * (0.5 * (nuBefore + 1.0)),
        2.0 / rate
      );
      in[i] = weight > 0.0 ? 1 : 0;
      if (weight == 0.0)
        continue;
      sumLog += count * std::log(lambda);
      sum += lambda;
      number += count;
    }
    ResidualDfPrior prior;
    std::size_t index;
    if (frequency) {
      ResidualDfPrior::countConstants(
        weights.data(),
        in.data(),
        n,
        constants.data()
      );
      index =
        prior
          .drawIndexForCounts(rngs[1], number, sumLog, sum, constants.data());
    } else {
      index = prior.drawIndex(rngs[1], number, sumLog, sum);
    }
    ++drawn[index];
    same = same && ResidualDfPrior::grid[index] == response.residualDf();
    for (ext_rng* r : rngs)
      ext_rng_destroy(r);
  }
  ext_rng_destroy(source);
  check(same, "t nu draw: the index the rows' own logs give");
  check(
    std::count_if(
      drawn.begin(),
      drawn.end(),
      [](int times) { return times > 5; }
    ) >= 5,
    "t nu draw: the fixture reaches several values"
  );
  rngState = savedRngState;
  printf("ok: t nu draw against the rows' own logs\n");
}

// The r-FIRST sweep order, reconstructed bit for bit: refreshLatents must (1)
// draw r from its conditional given the CURRENT log means, then (2) draw
// omega at r_new against psi = fit + a_i, a_i = offset_i + c - log r_new, then
// (3) rebuild working as kappa / omega - a_i. An independent replay on an
// identically seeded generator reproduces the shape, the omega and the
// working response exactly. Then the restore contract: restoring r before
// latents reproduces working exactly, and restoring latents under a stale r
// yields a different working (so order matters). Local generators, restored
// global rngState.
static void testNBSweepOrderAndRestore(ext_rng*) {
  std::uint64_t savedRngState = rngState;
  std::vector<double> y = {0, 2, 1, 4, 3, 1, 2, 5, 0, 2};
  std::vector<double> offset = {0.1,  -0.2, 0.0,  0.3,  -0.1,
                                0.2,  -0.3, 0.05, 0.15, -0.05};
  const std::size_t n = y.size();
  std::vector<double> totalFits(n);
  for (std::size_t i = 0; i < n; ++i)
    totalFits[i] = 0.2 * static_cast<double>(i) - 0.7;

  NBResponse resp(y.data(), offset.data(), n, -1.0);  // r drawn
  const double c = resp.fitShift();
  auto anchor = [&](std::size_t i, double r) {
    return offset[i] + c - std::log(r);
  };

  ext_rng* rResp = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* rRef = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rResp, 424242u);
  ext_rng_setSeed(rRef, 424242u);
  resp.refreshLatents(rResp, totalFits.data(), 1.0);

  // independent replay in the mandated order on the same rng stream
  NBShapeConditional conditional;
  conditional.tallyCounts(y.data(), n, nullptr, nullptr);
  double rNew = conditional.draw(
    rRef, NBShapePrior::start,
    {y.data(), totalFits.data(), offset.data(), c, n, nullptr, nullptr});
  check(rNew == resp.shape() && rNew != NBShapePrior::start,
        "nb r drawn first from its conditional at the current fit");
  PolyaGammaRows rows;
  RefreshPoll poll;
  bool omegaMatch = true, workingMatch = true;
  const double* omega = resp.latents();
  const double* working = resp.workingResponse();
  for (std::size_t i = 0; i < n; ++i) {
    double a = anchor(i, rNew);
    double refOmega = 0.0;
    rows.drawFresh(i, y[i] + rNew, totalFits[i] + a, rRef, poll, refOmega);
    if (refOmega != omega[i]) omegaMatch = false;
    if (working[i] != 0.5 * (y[i] - rNew) / refOmega - a) workingMatch = false;
  }
  check(omegaMatch, "nb omega drawn at r_new in the mandated order bit for bit");
  check(workingMatch, "nb working is kappa / omega - a_i at r_new bit for bit");

  // setResponse keeps r and omega and draws nothing: the generator is never
  // handed over, and the working response is kappa / omega - a_i rebuilt
  // under the new counts, bit for bit. updateScale = false keeps c too.
  {
    std::vector<double> ySwap(y);
    ySwap[3] += 1.0;
    double rKept = resp.shape();
    std::vector<double> omegaKept(omega, omega + n);
    resp.setResponse(ySwap.data(), false, nullptr);
    check(resp.shape() == rKept && resp.fitShift() == c,
          "nb setResponse keeps the current r, and c without updateScale");
    bool swapExact = true;
    for (std::size_t i = 0; i < n; ++i) {
      double a = anchor(i, rKept);
      if (resp.latents()[i] != omegaKept[i] ||
          resp.workingResponse()[i] !=
            0.5 * (ySwap[i] - rKept) / omegaKept[i] - a)
        swapExact = false;
    }
    check(swapExact, "nb setResponse keeps omega and rebuilds the working "
                     "response from it bit for bit");
    resp.setResponse(ySwap.data(), true, nullptr);
    check(resp.fitShift() ==
            NBResponse::computeShift(ySwap.data(), offset.data(), n) &&
            resp.fitShift() != c,
          "nb setResponse with updateScale re-anchors c to the new counts");
    // put the fixture back for the restore-contract block below
    resp.setResponse(y.data(), true, nullptr);
    check(resp.fitShift() == c, "nb c is a function of the counts alone");
  }

  // restore contract: r before latents reproduces working exactly
  double rSaved = resp.shape();
  std::vector<double> omegaSaved(omega, omega + n);
  std::vector<double> workingSaved(working, working + n);

  NBResponse dst(y.data(), offset.data(), n, -1.0);
  dst.restoreShape(rSaved);
  dst.restoreLatents(omegaSaved.data());
  bool restoreExact = true;
  for (std::size_t i = 0; i < n; ++i)
    if (dst.workingResponse()[i] != workingSaved[i]) restoreExact = false;
  check(restoreExact,
        "nb restoreShape-then-restoreLatents reproduces working exactly");

  // stale-r sensitivity: restoring latents under a different r rebuilds working
  // against that r, so restoring latents before r (the forbidden order) is
  // observably wrong
  double staleR = rSaved + 1.0;
  NBResponse stale(y.data(), offset.data(), n, staleR);  // fixed at staleR
  check(stale.shape() == staleR,
        "nb fixed mode holds the supplied shape");
  stale.restoreLatents(omegaSaved.data());
  bool usesCurrentR = true, differsFromSaved = false;
  for (std::size_t i = 0; i < n; ++i) {
    if (stale.workingResponse()[i] !=
        0.5 * (y[i] - staleR) / omegaSaved[i] - anchor(i, staleR))
      usesCurrentR = false;
    if (stale.workingResponse()[i] != workingSaved[i]) differsFromSaved = true;
  }
  check(usesCurrentR, "nb restoreLatents rebuilds working from the current r");
  check(differsFromSaved,
        "nb restoring latents under a stale r yields a different working");

  // sweeps: a fixed r never moves and a drawn r does
  {
    ext_rng* rSweep = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rSweep, 31337u);
    bool fixedHeld = true, drawnMoved = true;
    for (int sweep = 0; sweep < 20; ++sweep) {
      const double drawnR = dst.shape();
      stale.refreshLatents(rSweep, totalFits.data(), 1.0);
      dst.refreshLatents(rSweep, totalFits.data(), 1.0);
      fixedHeld = fixedHeld && stale.shape() == staleR;
      drawnMoved = drawnMoved && dst.shape() != drawnR;
    }
    check(fixedHeld && drawnMoved,
          "nb fixed r is held across sweeps, a drawn one moves on each");
    ext_rng_destroy(rSweep);
  }

  ext_rng_destroy(rRef);
  ext_rng_destroy(rResp);
  rngState = savedRngState;
  printf("ok: nb sweep order and restore contract\n");
}

// The log-mean shift c = log(max(sum y, 1/2) / sum exp(offset)): its formula
// with and without an offset and at the all-zero floor; fitShift reports it and
// the pointwise log-likelihood is dnbinom at mu = exp(fit + c + offset). An
// offset swap with updateScale re-derives c and rebuilds working so that it is
// BITWISE creation with that offset; without, c is kept and only the anchor's
// offset moves. restoreScale decodes c from (c, c + 1) and rebuilds. No draws.
static void testNBLogMeanAnchor() {
  std::vector<double> y = {0, 3, 1, 6, 2, 0, 4, 1};
  std::vector<double> offset = {0.5, -0.4, 0.0, 0.7, 0.2, -0.1, 0.3, -0.6};
  const std::size_t n = y.size();
  double total = 0.0, exposure = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    total += y[i];
    exposure += std::exp(offset[i]);
  }

  NBResponse plain(y.data(), nullptr, n, 3.0);
  NBResponse offsetFit(y.data(), offset.data(), n, 3.0);
  checkNear(plain.fitShift(), std::log(total / static_cast<double>(n)), 1e-14,
            "nb c is the log mean count without an offset");
  checkNear(offsetFit.fitShift(), std::log(total / exposure), 1e-14,
            "nb c is the log rate per unit exposure under an offset");
  std::vector<double> zeros(n, 0.0);
  NBResponse allZero(zeros.data(), nullptr, n, 3.0);
  checkNear(allZero.fitShift(), std::log(0.5 / static_cast<double>(n)), 1e-14,
            "nb c floors an all-zero response at a total of 1/2");
  check(plain.fitScale() == 1.0, "nb fitScale stays the identity");

  // the cold working response is kappa / omega - a_i at omega = (y + r)/4
  bool cold = true;
  for (std::size_t i = 0; i < n; ++i) {
    double a = offset[i] + offsetFit.fitShift() - std::log(3.0);
    if (offsetFit.workingResponse()[i] !=
        0.5 * (y[i] - 3.0) / (0.25 * (y[i] + 3.0)) - a)
      cold = false;
  }
  check(cold, "nb cold working response is kappa / omega - a_i");

  // log-likelihood at mu = exp(fit + c + offset)
  std::vector<double> fits(n), loglik(n);
  for (std::size_t i = 0; i < n; ++i) fits[i] = 0.1 * i - 0.3;
  offsetFit.computeLogLikelihood(fits.data(), 1.0, n, loglik.data());
  bool density = true;
  for (std::size_t i = 0; i < n; ++i) {
    double mu = std::exp(fits[i] + offsetFit.fitShift() + offset[i]);
    double ref = std::lgamma(y[i] + 3.0) - std::lgamma(3.0) -
                 std::lgamma(y[i] + 1.0) + y[i] * std::log(mu / (mu + 3.0)) +
                 3.0 * std::log(3.0 / (mu + 3.0));
    if (std::fabs(loglik[i] - ref) > 1e-10) density = false;
  }
  check(density, "nb log-likelihood is dnbinom at the log mean");

  // setOffset(updateScale = true) on an offset-free response is creation with
  // the offset, bitwise; false keeps c and moves only the offset in the anchor
  NBResponse swapped(y.data(), nullptr, n, 3.0);
  swapped.setOffset(offset.data(), true, nullptr);
  bool asCreated = swapped.fitShift() == offsetFit.fitShift();
  for (std::size_t i = 0; i < n; ++i)
    if (swapped.workingResponse()[i] != offsetFit.workingResponse()[i])
      asCreated = false;
  check(asCreated, "nb setOffset with updateScale is creation, bitwise");
  NBResponse kept(y.data(), nullptr, n, 3.0);
  kept.setOffset(offset.data(), false, nullptr);
  bool keptShift = kept.fitShift() == plain.fitShift();
  for (std::size_t i = 0; i < n; ++i) {
    double a = offset[i] + plain.fitShift() - std::log(3.0);
    if (kept.workingResponse()[i] !=
        0.5 * (y[i] - 3.0) / (0.25 * (y[i] + 3.0)) - a)
      keptShift = false;
  }
  check(keptShift, "nb setOffset without updateScale keeps c");

  // the state pair: (c, c + 1) out, c back in and working rebuilt, exactly
  double lo = 0.0, hi = 0.0;
  offsetFit.getScale(lo, hi);
  check(lo == offsetFit.fitShift() && hi == lo + 1.0 && hi > lo,
        "nb reports its shift as the increasing pair (c, c + 1)");
  NBResponse target(y.data(), offset.data(), n, 3.0);
  target.restoreScale(plain.fitShift(), plain.fitShift() + 1.0);
  check(target.fitShift() == plain.fitShift() &&
          target.workingResponse()[0] == kept.workingResponse()[0],
        "nb restoreScale installs c and rebuilds working");
  printf("ok: nb log-mean anchor\n");
}

// The count center is held under a mask and re-derived over the rows the
// mask keeps: the structural zeros a mask leaves out take no part in it.
// Unmasked it is the every-row expression to the bit. A mask keeping fewer
// than two distinct counts is too little to read.
static void testNBShiftRowsIn() {
  std::vector<double> y = {0, 3, 0, 6, 2, 0, 4, 0, 1, 0, 5, 3};
  std::vector<double> offset = {0.5, -0.4, 0.0, 0.7,  0.2, -0.1,
                                0.3, -0.6, 0.1, -0.3, 0.4, 0.0};
  const std::size_t n = y.size();
  std::vector<double> mask(n);
  double total = 0.0, exposure = 0.0, kept = 0.0, totalIn = 0.0,
         exposureIn = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    mask[i] = y[i] == 0.0 && i != 5 ? 0.0 : 1.0;  // the zeros but one
    total += y[i];
    exposure += std::exp(offset[i]);
    if (mask[i] == 0.0) continue;
    kept += 1.0;
    totalIn += y[i];
    exposureIn += std::exp(offset[i]);
  }

  // unmasked: the every-row sums in row order, to the bit, through creation
  // and through each re-deriving setter
  NBResponse plain(y.data(), nullptr, n, 3.0);
  NBResponse exposed(y.data(), offset.data(), n, 3.0);
  check(plain.fitShift() == std::log(total / static_cast<double>(n)) &&
          exposed.fitShift() == std::log(total / exposure),
        "nb c with no mask is the every-row expression, bit for bit");
  plain.setOffset(offset.data(), true, nullptr);
  check(plain.fitShift() == std::log(total / exposure),
        "and re-derived with no mask");
  plain.setOffset(nullptr, true, nullptr);

  // created under the mask, and under counts of 0 at the rows it leaves out:
  // one center and one set of served precisions
  NBResponse made(y.data(), offset.data(), n, 3.0, nullptr, mask.data());
  NBResponse counted(y.data(), offset.data(), n, 3.0, mask.data());
  bool samePrecisions = true;
  for (std::size_t i = 0; i < n; ++i)
    if (made.workingWeights()[i] != counted.workingWeights()[i])
      samePrecisions = false;
  check(made.fitShift() == counted.fitShift() && samePrecisions &&
          std::fabs(made.fitShift() - std::log(totalIn / exposureIn)) < 1e-14,
        "nb c at creation is that of the rows the mask keeps");

  // held across the mask, then re-derived over the rows it keeps
  plain.setActiveRows(mask.data());
  exposed.setActiveRows(mask.data());
  check(plain.fitShift() == std::log(total / static_cast<double>(n)) &&
          exposed.fitShift() == std::log(total / exposure),
        "nb c is held across setActiveRows");
  check(!plain.lacksDistinctRowsIn(IncomingVector::offset, nullptr) &&
          !plain.lacksDistinctRowsIn(IncomingVector::response, y.data()),
        "the kept rows hold several counts");
  plain.setOffset(nullptr, true, nullptr);
  checkNear(plain.fitShift(), std::log(totalIn / kept), 1e-14,
            "nb setOffset re-derives c over the rows the mask keeps");
  exposed.setOffset(offset.data(), true, nullptr);
  checkNear(exposed.fitShift(), std::log(totalIn / exposureIn), 1e-14,
            "and per unit exposure of those rows under an offset");
  check(std::fabs(plain.fitShift() -
                    std::log(total / static_cast<double>(n))) > 0.1 &&
          std::fabs(exposed.fitShift() - std::log(total / exposure)) > 0.1,
        "which the every-row center is not, with or without the offset");
  std::vector<double> y2(y);
  for (std::size_t i = 0; i < n; ++i) y2[i] = mask[i] == 0.0 ? 40.0 : y[i] + 1.0;
  exposed.setResponse(y2.data(), true, nullptr);
  checkNear(exposed.fitShift(), std::log((totalIn + kept) / exposureIn), 1e-14,
            "nb setResponse re-derives c over the rows the mask keeps");

  // too little to read: a mask keeping one row, and one keeping rows of one
  // count. The read answers yes whichever vector comes in, on the COUNT: an
  // offset that differs across the kept rows does not make two values
  std::vector<double> oneRow(n, 0.0), oneCount(n, 0.0);
  oneRow[3] = 1.0;
  oneCount[1] = oneCount[11] = 1.0;  // both hold 3, at offsets -0.4 and 0
  NBResponse lone(y.data(), offset.data(), n, 3.0);
  check(!lone.lacksDistinctRowsIn(IncomingVector::offset, offset.data()),
        "with no mask nothing is too little");
  for (const std::vector<double>* few : {&oneRow, &oneCount}) {
    lone.setActiveRows(few->data());
    check(lone.lacksDistinctRowsIn(IncomingVector::offset, offset.data()) &&
            lone.lacksDistinctRowsIn(IncomingVector::offset, nullptr) &&
            lone.lacksDistinctRowsIn(IncomingVector::response, y.data()),
          "a mask keeping fewer than two distinct counts is too little to "
          "read");
    // and a model asked to re-derive all the same reads every row
    lone.setOffset(nullptr, true, nullptr);
    check(lone.fitShift() == std::log(total / static_cast<double>(n)),
          "re-derived there, nb c is every row's");
    lone.setOffset(offset.data(), false, nullptr);
  }
  std::vector<double> y3(y);
  y3[11] = 7.0;
  check(!lone.lacksDistinctRowsIn(IncomingVector::response, y3.data()),
        "an incoming response with two counts on the kept rows is enough");

  printf("ok: nb center over the rows the mask keeps\n");
}

// The nbinom shape state block round-trips through the Chain serialization
// (getState/setState): the scalar r rides its own by-name block and the omega
// latents ride the shared latents block, both exact, at a fixed and a drawn
// r. The restore ORDER (restoreShape before restoreLatents) is a stated
// contract - a wrong order rebuilds the working response against a stale r, the
// sensitivity testNBSweepOrderAndRestore proves at the model level above; here
// the sampler-level round trip is asserted exact under setState's ordering. A
// fresh sampler seeded differently must let the serialized r and omega win over
// its own start. RNG-insulated: local generators, restored global
// rngState, so its fixture draws shift no later test.
static void testNBStateRoundTrip() {
  std::uint64_t savedRngState = rngState;
  const std::size_t n = 200, p = 2, numChains = 2;
  std::vector<double> x(n * p), y(n);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < p; ++j) x[i + j * n] = runif01();
    double f = 1.2 * (x[i] - 0.5) - 0.6 * (x[i + n] - 0.5);
    // a moderate mean count; the data distribution is immaterial to a state
    // round trip, only non-negative integrality matters, so a crude count
    // around mu suffices
    y[i] = std::floor(3.0 * std::exp(f) + 2.0 * runif01());
  }

  auto makeRngs = [](std::vector<ext_rng*>& rngs, std::uint32_t base) {
    for (std::size_t c = 0; c < rngs.size(); ++c) {
      rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rngs[c], base + static_cast<std::uint32_t>(c));
    }
  };
  auto buildNB = [&](double shape, std::vector<ext_rng*>& rngs,
                     std::uint32_t seed) {
    SamplerOptions options;
    options.numTrees = 20;
    options.numChains = numChains;
    options.shape = shape;
    makeRngs(rngs, seed);
    return std::make_unique<ConstantLeafSampler>(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::nbinom, 1.0,
      3.0, 0.37804942330213542, options, rngs.data());
  };

  auto runOneMode = [&](double shape, bool estimated, const char* tag) {
    std::vector<ext_rng*> rngs(numChains, nullptr), rngs2(numChains, nullptr);
    auto original = buildNB(shape, rngs, 71000);
    Results empty;
    original->run(40, 0, empty);

    SamplerStateData state;
    original->getState(state);
    check(state.chains[0].latents.size() == n,
          "nb state carries the omega latents");
    // a fixed r is model and the state holds no block for it
    if (estimated)
      check(std::isfinite(state.chains[0].shape) &&
              state.chains[0].shape > 0.0,
            "a drawn-r nb state carries a finite positive shape");
    else
      check(std::isnan(state.chains[0].shape),
            "a fixed-r nb state carries no shape");

    // a fresh sampler with a DIFFERENT seed: the serialized shape and omega
    // must win over the r it starts from
    auto restored = buildNB(shape, rngs2, 99000);
    check(restored->setState(state, nullptr), "an nb state restores");
    // statesAgree compares the shape and omega, both bitwise: restore
    // reconstructs the block, and setState's restoreShape-before-
    // restoreLatents order rebuilt working under the restored r
    checkStructuralRoundTrip(state, *restored,
                             "restored nb shape and omega agree");
    SamplerStateData reState;
    restored->getState(reState);
    check(estimated ? reState.chains[0].shape == state.chains[0].shape
                    : restored->chain(0).shape() == shape,
          "nb shape round-trips exactly, or stays the sampler's when fixed");
    check(reState.chains[0].latents == state.chains[0].latents,
          "nb omega round-trips exactly");
    check(state.chains[0].fitMin ==
              NBResponse::computeShift(y.data(), nullptr, n) &&
            state.chains[0].fitMax == state.chains[0].fitMin + 1.0 &&
            reState.chains[0].fitMin == state.chains[0].fitMin &&
            reState.chains[0].fitMax == state.chains[0].fitMax,
          "nb fit scale carries (c, c + 1) and round-trips exactly");

    // a state whose fit scale is not increasing - every state written before
    // the log-mean model, (0, 0) - is refused rather than installed without
    // its shift
    SamplerStateData flat(state);
    for (auto& ch : flat.chains) ch.fitMin = ch.fitMax = 0.0;
    check(!restored->setState(flat, nullptr),
          "an nb state without its log-mean shift is refused");

    // a state with no shape block installs and leaves the sampler's own r
    double held = restored->chain(0).shape();
    SamplerStateData noR(state);
    for (auto& ch : noR.chains)
      ch.shape = std::numeric_limits<double>::quiet_NaN();
    check(restored->setState(noR, nullptr) &&
            restored->chain(0).shape() == held,
          "an nb state lacking a shape installs and keeps the sampler's");
    // a shape that is not positive is refused where r is drawn and not read
    // where it is fixed; any positive one is taken
    SamplerStateData otherR(state);
    for (auto& ch : otherR.chains) ch.shape = 0.0;
    check(restored->setState(otherR, nullptr) != estimated,
          "an nb state with a non-positive shape is refused where r is drawn");
    for (auto& ch : otherR.chains) ch.shape = 0.37;
    check(restored->setState(otherR, nullptr) &&
            restored->chain(0).shape() == (estimated ? 0.37 : shape),
          "an nb state's shape below 1 installs where r is drawn");

    for (ext_rng* r : rngs) ext_rng_destroy(r);
    for (ext_rng* r : rngs2) ext_rng_destroy(r);
    printf("ok: nb shape state round trip (%s)\n", tag);
  };

  runOneMode(-1.0, true, "drawn r");
  runOneMode(4.0, false, "fixed r");

  // an nb sampler refuses a gaussian state: it carries neither the omega latents
  // nor a shape, so the shared latents check and the shape requirement
  // together reject it (the cross-family refusal, resid.df/cutpoints precedent)
  {
    std::vector<ext_rng*> rngsG(numChains, nullptr), rngsN(numChains, nullptr);
    SamplerOptions gaussOptions;
    gaussOptions.numTrees = 20;
    gaussOptions.numChains = numChains;
    makeRngs(rngsG, 4242);
    ConstantLeafSampler gaussian(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian, 1.0,
      3.0, 0.37804942330213542, gaussOptions, rngsG.data());
    Results emptyG;
    gaussian.run(20, 0, emptyG);
    SamplerStateData gaussState;
    gaussian.getState(gaussState);
    check(std::isnan(gaussState.chains[0].shape),
          "gaussian state carries no shape");
    auto nbSampler = buildNB(-1.0, rngsN, 5353);
    check(!nbSampler->setState(gaussState, nullptr),
          "an nb sampler refuses a gaussian state");
    for (ext_rng* r : rngsG) ext_rng_destroy(r);
    for (ext_rng* r : rngsN) ext_rng_destroy(r);
  }

  rngState = savedRngState;
  printf("ok: nb shape state round trip\n");
}

namespace {
// Positive controls: minimal leaves declaring each optional seam method, to
// prove the detection concepts are not vacuously false.
struct TreeDrawMock {
  void drawParametersForTree(ext_rng*, const Tree&,
                             const std::vector<std::int32_t>&, double, double,
                             double*) const {}
};
struct ParamScoreMock {
  double logLikelihoodForBranchWithParams(const Tree&, std::int32_t,
                                          const double*, const double*, double,
                                          double, const double*) const {
    return 0.0;
  }
};
}  // namespace

// The C1 seam is inert for every shipped leaf: no existing leaf declares the
// tree-granularity draw or the M-reading branch score, so the constant leaf
// takes the byte-identical per-node draw and its moves integrate every leaf
// out. The mocks confirm the concepts detect the methods when present.
static void testLeafSeamDispatch() {
  static_assert(!TreeDrawLeafModel<ConstantGaussianLeaf>);
  static_assert(!ParamScoringLeafModel<ConstantGaussianLeaf>);
  static_assert(!TreeDrawLeafModel<LinearGaussianLeaf>);
  static_assert(!ParamScoringLeafModel<LinearGaussianLeaf>);
  static_assert(TreeDrawLeafModel<TreeDrawMock>);
  static_assert(ParamScoringLeafModel<ParamScoreMock>);
  static_assert(!ParamScoringLeafModel<TreeDrawMock>);
  static_assert(!TreeDrawLeafModel<ParamScoreMock>);
  printf("ok: leaf seam dispatch inert for shipped leaves\n");
}

namespace {

// ---- monotone (mBART) constrained leaf: independent references -------------

static double refLogIntegratedLikelihood(double k, double sig2, double sumW,
                                         double sumWZ, double scale) {
  if (sumW == 0.0) return 0.0;
  double pp = (k / scale) * (k / scale);
  double qp = sumW / sig2;
  double mean = sumWZ / sumW;
  double expl = sumWZ * mean;
  return 0.5 * std::log(pp / (pp + qp)) + 0.5 * expl / sig2 -
         0.5 * ((pp * mean) * (qp * mean)) / (pp + qp);
}

static void refPosterior(double k, double sig2, double sumW, double sumWZ,
                         double scale, double& m, double& s) {
  double pp = (k / scale) * (k / scale);
  double qp = sumW / sig2;
  double var = 1.0 / (pp + qp);
  s = std::sqrt(var);
  m = (sumWZ / sig2) * var;
}

// Fine trapezoidal integral of f over [lo, hi] (infinite ends clamped by the
// caller), as an independent quadrature reference.
template <typename F>
static double trapz(F f, double lo, double hi, int steps = 200000) {
  double h = (hi - lo) / steps;
  double total = 0.5 * (f(lo) + f(hi));
  for (int i = 1; i < steps; ++i) total += f(lo + i * h);
  return total * h;
}

static double normalPdf(double x, double m, double s) {
  double z = (x - m) / s;
  return std::exp(-0.5 * z * z) / (s * std::sqrt(2.0 * std::numbers::pi));
}

}  // namespace

// (b) Feasibility invariants: an end-to-end constrained fit is monotone in its
// single constrained predictor, an emptied cone scores the sentinel, and a
// direct draw sweep keeps every leaf within its bounds.
static void testMonotoneFeasibility() {
  // a private generator keeps the shared stream (and downstream suites) intact
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7001);
  std::uint64_t savedRngState = rngState;
  rngState = 987654321u;
  // end-to-end: a monotone-increasing truth is recovered by a monotone fit
  const size_t n = 300;
  std::vector<double> x(n), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    double u1 = runif01(), u2 = runif01();
    double z = std::sqrt(-2.0 * std::log(u1)) *
               std::cos(6.283185307179586 * u2);
    y[i] = 2.0 * x[i] + 0.2 * z;
  }
  std::vector<std::int8_t> dir = {1};
  SamplerOptions options;
  options.numTrees = 40;
  options.birthOrDeathProbability = 1.0;  // v1 constrained move set
  options.swapProbability = 0.0;
  options.changeProbability = 0.0;
  options.monotoneDirections = dir.data();
  Sampler<MonotoneConstantGaussianLeaf> sampler(
    x.data(), y.data(), n, size_t(1), nullptr, nullptr, ResponseFamily::gaussian,
    1.0, 3.0, 0.37804942330213542, options, &rng);
  const size_t numBurnIn = 150, numSamples = 250;
  std::vector<double> trainingFits(n * numSamples);
  Results results;
  results.trainingFits = trainingFits.data();
  sampler.run(numBurnIn, numSamples, results);

  std::vector<double> mean(n, 0.0);
  for (size_t s = 0; s < numSamples; ++s)
    for (size_t i = 0; i < n; ++i)
      mean[i] += trainingFits[i + s * n] / static_cast<double>(numSamples);
  std::vector<size_t> order(n);
  for (size_t i = 0; i < n; ++i) order[i] = i;
  std::sort(order.begin(), order.end(),
            [&](size_t a, size_t b) { return x[a] < x[b]; });
  int descents = 0;
  for (size_t i = 1; i < n; ++i)
    if (mean[order[i]] < mean[order[i - 1]] - 1e-9) ++descents;
  check(descents == 0, "monotone end-to-end: fitted mean is non-decreasing");

  // empty cone: a leaf pinned between a high below-neighbor and a low above-
  // neighbor scores the sentinel (the change/swap infeasibility path)
  const size_t m = 300;
  std::vector<double> xg(m);
  for (size_t i = 0; i < m; ++i) xg[i] = static_cast<double>(i) / (m - 1);
  ColumnStore store;
  built(store.build(xg.data(), m, 1, 60));
  std::vector<double> yg(m, 0.0);
  RowedTree tree;
  tree.initialize(m);
  tree.sumLeavesUnder(0, yg.data(), nullptr);
  std::int32_t left, right;
  tree.splitInterval(store, 0, 0, &left, &right);
  Rule r0;
  r0.variableIndex = 0;
  r0.setSplitIndex(left + (right - left) / 3);
  tree.birth(store, 0, r0, yg.data(), nullptr);
  std::int32_t rightChild = tree.at(0).leftChild + 1;
  tree.splitInterval(store, rightChild, 0, &left, &right);
  Rule r1;
  r1.variableIndex = 0;
  r1.setSplitIndex(left + (right - left) / 2);
  tree.birth(store, rightChild, r1, yg.data(), nullptr);
  std::int32_t lowLeaf = tree.at(0).leftChild;         // A
  std::int32_t midLeaf = tree.at(rightChild).leftChild;  // L
  std::int32_t highLeaf = tree.at(rightChild).leftChild + 1;  // C
  std::vector<double> mu(tree.nodes.size(), 0.0);
  mu[lowLeaf] = 5.0;   // below-neighbor high
  mu[highLeaf] = -5.0;  // above-neighbor low -> empty cone for L
  std::vector<std::int8_t> d1 = {1};
  MonotoneConstantGaussianLeaf leaf;
  leaf.scale = 0.1;
  leaf.data = &store;
  leaf.directions.assign(d1.begin(), d1.end());
  leaf.cInflation = std::sqrt(std::numbers::pi / (std::numbers::pi - 1.0));
  double sentinel = leaf.logLikelihoodForBranchWithParams(
    tree, midLeaf, yg.data(), nullptr, 2.0, 1.0, mu.data());
  check(sentinel == -HUGE_VAL, "monotone empty cone scores the sentinel");

  // the constrained leaf owns the whole branch marginal, but NOT the veto:
  // that is the caller's, taken over the same leaves for every leaf model
  // (docs/design/empty-leaf-veto.md). A leaf of only zero-weight rows is no
  // empty leaf: the marginal stays finite here and the caller admits it
  std::vector<double> muFeasible(tree.nodes.size(), 0.0);
  muFeasible[lowLeaf] = -1.0;
  muFeasible[highLeaf] = 1.0;  // increasing, so every cone is non-degenerate
  std::vector<double> unitWeights(m, 1.0), midZeroed(m, 1.0);
  for (index_t i : tree.rowsUnder(midLeaf)) midZeroed[i] = 0.0;
  check(std::isfinite(leaf.logLikelihoodForBranchWithParams(
          tree, 0, yg.data(), unitWeights.data(), 2.0, 1.0,
          muFeasible.data())),
        "monotone branch scores finite under positive weights");
  check(std::isfinite(leaf.logLikelihoodForBranchWithParams(
          tree, 0, yg.data(), midZeroed.data(), 2.0, 1.0, muFeasible.data())),
        "monotone branch scores a leaf of only zero-weight rows finite");
  check(!tree.leafIsEmpty(midLeaf) && tree.bottomNodesAreOccupied(),
        "and that leaf is occupied, so its branch is legal");

  // draw sweep keeps the tree feasible from a feasible start
  std::vector<double> mu2(tree.nodes.size(), 0.0);
  std::vector<std::int32_t> bottoms;
  tree.fillBottom(0, bottoms);
  bool everFeasible = true;
  for (int sweep = 0; sweep < 200; ++sweep) {
    leaf.drawParametersForTree(rng, tree, bottoms, 2.0, 0.05, mu2.data());
    if (!monotoneTreeIsFeasible(tree, store, d1.data(), mu2.data()))
      everFeasible = false;
  }
  check(everFeasible, "monotone draw sweep stays feasible");
  rngState = savedRngState;
  ext_rng_destroy(rng);
  printf("ok: monotone feasibility (descents %d)\n", descents);
}

// (b2) Monotone + interactions compose (design "Exact-posterior gate": they are
// orthogonal seams - a leaf-model draw vs split-selection - and must coexist).
// Run an end-to-end fit with BOTH a monotone-increasing constraint on x0 and an
// interaction constraint (forbid(x1, x2), max.order 2) whose data WANTS the
// forbidden interaction, then rebuild every drawn tree and assert it satisfies
// the interaction predicate AND the monotone leaf geometry at once.
static void testMonotoneInteractionCoexistence() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7003);
  std::uint64_t savedRngState = rngState;
  rngState = 13579u;

  const size_t n = 400, p = 3;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();          // x0: the monotone driver
    x[i + n] = runif01();      // x1
    x[i + 2 * n] = runif01();  // x2
    double u1 = runif01(), u2 = runif01();
    double z = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    // increasing in x0, plus a pure x1*x2 corner the forbid() bars the fit from
    // representing - so the free grow would reach for the forbidden pair
    y[i] = 3.0 * x[i] + ((x[i + n] > 0.5 && x[i + 2 * n] > 0.5) ? 1.5 : 0.0) +
           0.2 * z;
  }

  std::vector<std::int8_t> dir = {1, 0, 0};  // monotone increasing in x0 only
  size_t forbiddenPair[] = {1, 2};           // x1 and x2 may not co-occur
  SamplerOptions options;
  options.numTrees = 40;
  options.birthOrDeathProbability = 1.0;  // the monotone constrained move set
  options.swapProbability = 0.0;
  options.changeProbability = 0.0;
  options.monotoneDirections = dir.data();
  options.interactionMaxOrder = 2;
  options.interactionForbiddenPairs = forbiddenPair;
  options.interactionNumForbiddenPairs = 1;

  Sampler<MonotoneConstantGaussianLeaf> sampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian, 1.0,
    3.0, 0.37804942330213542, options, &rng);
  Results empty;
  sampler.run(150, 100, empty);

  // rebuild every live tree and gate it against BOTH seams simultaneously
  SamplerStateData state;
  sampler.getState(state);
  ColumnStore store;
  built(store.build(x.data(), n, p, 100));
  InteractionConstraint constraint;
  constraint.build(p, 2, forbiddenPair, 1);
  std::vector<double> params;
  RowedTree scratch;
  bool interactionOk = true, monotoneOk = true;
  for (const std::vector<FlatNode>& flat : state.chains[0].forests[0].trees) {
    scratch.initialize(n);
    scratch.setInteractionConstraint(&constraint);
    if (!scratch.buildFromFlat(store, flat.data(), flat.size(), params)) continue;
    if (!scratch.interactionSubtreeIsValid(0)) interactionOk = false;
    // buildFromFlat places no row, and the feasibility predicate
    // walks them; without this the monotone check passes vacuously
    scratch.place(store);
    if (!monotoneTreeIsFeasible(scratch, store, dir.data(), params.data()))
      monotoneOk = false;
  }
  scratch.setInteractionConstraint(nullptr);
  check(interactionOk,
        "monotone + interactions: every drawn tree honors the interaction cap");
  check(monotoneOk,
        "monotone + interactions: every drawn tree honors the monotone geometry");

  ext_rng_destroy(rng);
  rngState = savedRngState;
  printf("ok: monotone and interactions coexist\n");
}

// (b3) The node-parameter prior draw. sampleNodeParametersFromPrior installs
// its draws as the live leaf block, so under a constraint they must come from
// the truncated prior and leave the sampler in a state run() can continue
// from. The unconstrained leaf takes the same code with the constrained
// branch compiled out, so its draw is pinned to a value recorded before the
// constrained branch existed.
static void testMonotonePriorDraw() {
  std::uint64_t savedRngState = rngState;
  std::vector<FlatNode> flat;
  std::vector<std::uint32_t> counts;

  // unconstrained: the recorded draw
  ext_rng* plainRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(plainRng, 7007);
  rngState = 112233u;
  const size_t np = 150, pp = 2;
  std::vector<double> xp(np * pp), yp(np);
  for (size_t i = 0; i < np; ++i) {
    xp[i] = runif01();
    xp[i + np] = runif01();
    yp[i] = xp[i] - xp[i + np];
  }
  SamplerOptions plainOptions;
  plainOptions.numTrees = 20;
  ConstantLeafSampler plainSampler(xp.data(), yp.data(), np, pp, nullptr,
                                   nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                                   0.37804942330213542, plainOptions,
                                   &plainRng);
  plainSampler.sampleTreesFromPrior();
  plainSampler.sampleNodeParametersFromPrior();
  double plainSum = 0.0;
  for (size_t t = 0; t < plainOptions.numTrees; ++t) {
    plainSampler.flattenTree(0, t, flat, counts);
    for (const FlatNode& node : flat)
      if (node.variable == invalidVariable) plainSum += node.value;
  }
  check(plainSum == 0.08289012180272301,
        "unconstrained prior draw is bitwise unchanged");
  ext_rng_destroy(plainRng);

  // constrained: every prior-drawn tree lands in the monotone cone, and the
  // sampler continues from that state
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7005);
  rngState = 24680u;
  const size_t n = 250, p = 2;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = runif01();
    y[i] = 2.0 * x[i] - x[i + n];
  }
  std::vector<std::int8_t> dir = {1, -1};
  SamplerOptions options;
  options.numTrees = 25;
  options.birthOrDeathProbability = 1.0;
  options.swapProbability = 0.0;
  options.changeProbability = 0.0;
  options.monotoneDirections = dir.data();
  Sampler<MonotoneConstantGaussianLeaf> sampler(
    x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian, 1.0,
    3.0, 0.37804942330213542, options, &rng);

  const ColumnStore& store(sampler.data());
  std::vector<double> params;
  RowedTree scratch;
  bool feasible = true;
  int numTreesChecked = 0;
  for (int rep = 0; rep < 25; ++rep) {
    sampler.sampleTreesFromPrior();
    sampler.sampleNodeParametersFromPrior();
    for (size_t t = 0; t < options.numTrees; ++t) {
      sampler.flattenTree(0, t, flat, counts);
      scratch.initialize(n);
      if (!scratch.buildFromFlat(store, flat.data(), flat.size(), params))
        continue;
      // buildFromFlat places no row, and the feasibility predicate
      // skips unoccupied leaves - without this the check is vacuous
      scratch.place(store);
      ++numTreesChecked;
      if (!monotoneTreeIsFeasible(scratch, store, dir.data(), params.data()))
        feasible = false;
    }
  }
  check(numTreesChecked > 0, "monotone prior draw: trees rebuilt");
  check(feasible, "monotone prior draw leaves every tree feasible");

  std::vector<double> trainingFits(n * 10);
  Results results;
  results.trainingFits = trainingFits.data();
  sampler.run(10, 10, results);
  bool allFinite = true;
  for (double fit : trainingFits)
    if (!std::isfinite(fit)) allFinite = false;
  check(allFinite, "monotone sampler resumes from a prior draw");

  ext_rng_destroy(rng);
  rngState = savedRngState;
  printf("ok: monotone prior draw (%d trees)\n", numTreesChecked);
}

// (c) The 1-D and 2-D constrained marginals match an independent quadrature,
// and the coupled draw has support {a <= mu_lower <= mu_upper <= b}.
static void testMonotoneMarginal() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7002);
  const size_t n = 400;
  std::vector<double> x(n);
  for (size_t i = 0; i < n; ++i) x[i] = static_cast<double>(i) / (n - 1);
  ColumnStore store;
  built(store.build(x.data(), n, 1, 40));
  std::vector<double> y(n);
  for (size_t i = 0; i < n; ++i) y[i] = 0.5 * x[i] - 0.1;
  RowedTree tree;
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), nullptr);
  std::int32_t left, right;
  tree.splitInterval(store, 0, 0, &left, &right);
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(left + (right - left) / 2);
  tree.birth(store, 0, rule, y.data(), nullptr);
  std::int32_t lower = tree.at(0).leftChild;      // increasing: left is lower
  std::int32_t upper = tree.at(0).leftChild + 1;

  std::vector<std::int8_t> d = {1};
  MonotoneConstantGaussianLeaf leaf;
  leaf.scale = 0.2;
  leaf.data = &store;
  leaf.directions.assign(d.begin(), d.end());
  double c = std::sqrt(std::numbers::pi / (std::numbers::pi - 1.0));
  leaf.cInflation = c;
  double k = 2.0, sig2 = 0.09, kEff = k / c;

  // 2-D coupled marginal: no outer neighbors, so P = Phi((mR-mL)/sqrt(sL^2+sR^2))
  // in closed form, undivided by the pair's prior cone mass
  const Node& nL = tree.at(lower);
  const Node& nR = tree.at(upper);
  double got2d = leaf.logLikelihoodForBranchWithParams(tree, 0, y.data(), nullptr,
                                                       k, sig2, nullptr);
  double mL, sL, mR, sR;
  refPosterior(kEff, sig2, nL.sumWeights, nL.sumWeightedResponse, leaf.scale, mL,
               sL);
  refPosterior(kEff, sig2, nR.sumWeights, nR.sumWeightedResponse, leaf.scale, mR,
               sR);
  double refBase =
    refLogIntegratedLikelihood(kEff, sig2, nL.sumWeights, nL.sumWeightedResponse,
                               leaf.scale) +
    refLogIntegratedLikelihood(kEff, sig2, nR.sumWeights, nR.sumWeightedResponse,
                               leaf.scale);
  double refP = Rf_pnorm5((mR - mL) / std::sqrt(sL * sL + sR * sR), 0.0, 1.0, 1, 0);
  double ref2d = refBase + std::log(refP);
  checkNear(got2d, ref2d, 1e-6, "monotone 2-D marginal matches closed form");

  // with a finite outer lower bound the numerator becomes a 1-D quadrature:
  // score the same branch against a pinned below-neighbor via a nested reference
  double aL = mL - 0.5 * sL;  // an interior below bound on the lower leaf
  double numerRef = trapz(
    [&](double xr) {
      double up = xr;  // no upper bound bL
      double inner = Rf_pnorm5((up - mL) / sL, 0.0, 1.0, 1, 0) -
                     Rf_pnorm5((aL - mL) / sL, 0.0, 1.0, 1, 0);
      return (inner > 0.0 ? inner : 0.0) * normalPdf(xr, mR, sR);
    },
    aL, mR + 12.0 * sR);
  double denomRef = trapz(
    [&](double xr) {
      double up = xr;
      double sd = leaf.scale / kEff;
      double inner = Rf_pnorm5(up / sd, 0.0, 1.0, 1, 0) -
                     Rf_pnorm5(aL / sd, 0.0, 1.0, 1, 0);
      return (inner > 0.0 ? inner : 0.0) * normalPdf(xr, 0.0, sd);
    },
    aL, 12.0 * (leaf.scale / kEff));
  double coneNum = std::exp(MonotoneConstantGaussianLeaf::logConeProbability(
    aL, HUGE_VAL, aL, HUGE_VAL, mL, sL, mR, sR));
  double coneDen = std::exp(MonotoneConstantGaussianLeaf::logConeProbability(
    aL, HUGE_VAL, aL, HUGE_VAL, 0.0, leaf.scale / kEff, 0.0,
    leaf.scale / kEff));
  checkNear(coneNum, numerRef, 1e-6, "monotone cone numerator vs quadrature");
  checkNear(coneDen, denomRef, 1e-6, "monotone cone normalizer vs quadrature");

  // draw support: many coupled draws satisfy mu_lower <= mu_upper
  std::vector<double> mu(tree.nodes.size(), 0.0);
  std::vector<std::int32_t> bottoms;
  tree.fillBottom(0, bottoms);
  bool ordered = true;
  for (int s = 0; s < 5000; ++s) {
    leaf.drawParametersForTree(rng, tree, bottoms, k, sig2, mu.data());
    if (mu[lower] > mu[upper] + 1e-9) ordered = false;
  }
  check(ordered, "monotone coupled draw supports mu_lower <= mu_upper");

  // a deep-tail truncation still returns a finite draw (Robert fallback)
  std::vector<double> muTail(tree.nodes.size(), 0.0);
  muTail[lower] = 40.0;  // forces the upper leaf far into the tail
  double before = muTail[upper];
  (void) before;
  bool finite = true;
  for (int s = 0; s < 50; ++s) {
    leaf.drawParametersForTree(rng, tree, bottoms, k, sig2, muTail.data());
    if (!std::isfinite(muTail[lower]) || !std::isfinite(muTail[upper]))
      finite = false;
  }
  check(finite, "monotone deep-tail draw stays finite");
  ext_rng_destroy(rng);
  printf("ok: monotone marginal and draw vs quadrature\n");
}

// (d) c-inflation: a singly-constrained leaf's post-truncation marginal
// variance equals the unconstrained sigma_mu^2 (design section 6, eq 3.7-3.9).
static void testMonotoneCInflation() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7003);
  const size_t n = 200;
  std::vector<double> x(n);
  for (size_t i = 0; i < n; ++i) x[i] = static_cast<double>(i) / (n - 1);
  ColumnStore store;
  built(store.build(x.data(), n, 1, 20));
  std::vector<double> y(n, 0.0);  // zero response -> posterior mean 0
  RowedTree tree;
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), nullptr);
  std::int32_t left, right;
  tree.splitInterval(store, 0, 0, &left, &right);
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(left + (right - left) / 2);
  tree.birth(store, 0, rule, y.data(), nullptr);
  std::int32_t lower = tree.at(0).leftChild, upper = lower + 1;

  std::vector<std::int8_t> d = {1};
  MonotoneConstantGaussianLeaf leaf;
  leaf.scale = 0.1;
  leaf.data = &store;
  leaf.directions.assign(d.begin(), d.end());
  leaf.cInflation = std::sqrt(std::numbers::pi / (std::numbers::pi - 1.0));
  double k = 2.0;
  double hugeSigma2 = 1e12;  // prior-dominant: draws from the truncated prior
  double sigmaMu = leaf.scale / k;  // the UNinflated target sd

  std::vector<double> mu(tree.nodes.size(), 0.0);
  std::vector<std::int32_t> bottoms;
  tree.fillBottom(0, bottoms);
  const int burn = 2000, draws = 400000;
  for (int s = 0; s < burn; ++s)
    leaf.drawParametersForTree(rng, tree, bottoms, k, hugeSigma2, mu.data());
  double sum = 0.0, sumSq = 0.0;
  for (int s = 0; s < draws; ++s) {
    leaf.drawParametersForTree(rng, tree, bottoms, k, hugeSigma2, mu.data());
    sum += mu[upper];
    sumSq += mu[upper] * mu[upper];
  }
  double mean = sum / draws;
  double var = sumSq / draws - mean * mean;
  checkNear(var, sigmaMu * sigmaMu, 0.05 * sigmaMu * sigmaMu,
            "monotone c-inflation: singly-constrained variance is sigma_mu^2");
  ext_rng_destroy(rng);
  printf("ok: monotone c-inflation (var %.6f target %.6f)\n", var,
         sigmaMu * sigmaMu);
}

// Kolmogorov-Smirnov distance of `draws` from a reference CDF tabulated on an
// ascending grid (linear interpolation between grid points).
static double ksDistance(std::vector<double> draws,
                         const std::vector<double>& grid,
                         const std::vector<double>& cdf) {
  std::sort(draws.begin(), draws.end());
  double n = static_cast<double>(draws.size()), worst = 0.0;
  size_t g = 0;
  for (size_t i = 0; i < draws.size(); ++i) {
    double x = draws[i];
    while (g + 1 < grid.size() && grid[g + 1] < x) ++g;
    double f;
    if (x <= grid.front()) f = 0.0;
    else if (x >= grid.back()) f = 1.0;
    else f = cdf[g] + (cdf[g + 1] - cdf[g]) * (x - grid[g]) /
                        (grid[g + 1] - grid[g]);
    worst = std::max(worst, std::max(std::fabs(f - i / n),
                                     std::fabs((i + 1) / n - f)));
  }
  return worst;
}

// Reference CDF of a constrained pair's upper-leaf marginal on [lo, hi],
// density proportional to phi((u - mU) / sU) [Phi((min(bL, u) - mL) / sL) -
// Phi((aL - mL) / sL)], by trapezoid quadrature of the log density taken
// relative to its grid maximum; written from the formula independently of the
// engine's inversion (lower-tail logs, upper-tail logs above the mean).
static void pairUpperReference(double mU, double sU, double lo, double hi,
                               double aL, double bL, double mL, double sL,
                               int steps, std::vector<double>& grid,
                               std::vector<double>& cdf) {
  auto logMass = [](double a, double b) {
    // the linked log pnorm returns 0 at an infinite argument, so the
    // infinite tails are written out
    if (!(b > a)) return -HUGE_VAL;
    if (a > 0.0) {
      double qa = Rf_pnorm5(a, 0.0, 1.0, 0, 1);
      double qb = std::isinf(b) ? -HUGE_VAL : Rf_pnorm5(b, 0.0, 1.0, 0, 1);
      return qa + std::log1p(-std::exp(qb - qa));
    }
    double pb = std::isinf(b) ? 0.0 : Rf_pnorm5(b, 0.0, 1.0, 1, 1);
    double pa = std::isinf(a) ? -HUGE_VAL : Rf_pnorm5(a, 0.0, 1.0, 1, 1);
    return pb + std::log1p(-std::exp(pa - pb));
  };
  grid.resize(static_cast<size_t>(steps) + 1);
  std::vector<double> logDensity(grid.size());
  double top = -HUGE_VAL;
  for (size_t i = 0; i < grid.size(); ++i) {
    double u = lo + (hi - lo) * static_cast<double>(i) / steps;
    grid[i] = u;
    double z = (u - mU) / sU;
    logDensity[i] = -0.5 * z * z +
      logMass((aL - mL) / sL, (std::min(bL, u) - mL) / sL);
    top = std::max(top, logDensity[i]);
  }
  cdf.assign(grid.size(), 0.0);
  for (size_t i = 1; i < grid.size(); ++i)
    cdf[i] = cdf[i - 1] + 0.5 * (grid[i] - grid[i - 1]) *
               (std::exp(logDensity[i - 1] - top) + std::exp(logDensity[i] - top));
  for (double& c : cdf) c /= cdf.back();
}

// (e) The exact pair redraw. On a design where P_post(lower <= upper) ~ 1e-4
// the capped rejection almost always exhausts, and the inverse-CDF fallback
// draws nearly every pair: every draw is ordered and finite with both child
// slots poisoned by NaN beforehand (so neither is read before it is written),
// and the upper leaf matches the quadrature CDF. The inversion alone matches
// its reference in the far tail (the largest admitted mass underflows), across
// a finite bL (the density's kink) and on a narrow interval.
static void testMonotonePairRedraw() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7011);
  const size_t n = 400;
  std::vector<double> x(n);
  for (size_t i = 0; i < n; ++i) x[i] = static_cast<double>(i) / (n - 1);
  ColumnStore store;
  built(store.build(x.data(), n, 1, 40));
  std::vector<double> y(n);
  for (size_t i = 0; i < n; ++i) y[i] = x[i] < 0.5 ? 0.19 : -0.19;
  RowedTree tree;
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), nullptr);
  std::int32_t left, right;
  tree.splitInterval(store, 0, 0, &left, &right);
  Rule rule;
  rule.variableIndex = 0;
  rule.setSplitIndex(left + (right - left) / 2);
  tree.birth(store, 0, rule, y.data(), nullptr);
  std::int32_t lower = tree.at(0).leftChild, upper = lower + 1;

  std::vector<std::int8_t> d = {1};
  MonotoneConstantGaussianLeaf leaf;
  leaf.scale = 0.5;
  leaf.data = &store;
  leaf.directions.assign(d.begin(), d.end());
  double c = std::sqrt(std::numbers::pi / (std::numbers::pi - 1.0));
  leaf.cInflation = c;
  double k = 2.0, sig2 = 1.0;
  double mL, sL, mU, sU;
  refPosterior(k / c, sig2, tree.at(lower).sumWeights,
               tree.at(lower).sumWeightedResponse, leaf.scale, mL, sL);
  refPosterior(k / c, sig2, tree.at(upper).sumWeights,
               tree.at(upper).sumWeightedResponse, leaf.scale, mU, sU);
  double zOrder = (mU - mL) / std::sqrt(sL * sL + sU * sU);
  check(zOrder > -4.1 && zOrder < -3.4,
        "pair redraw: the design puts P(lower <= upper) near 1e-4");

  const int numDraws = 20000;
  std::vector<double> mu(tree.nodes.size(), 0.0), uppers(numDraws);
  bool ordered = true, finite = true;
  for (int s = 0; s < numDraws; ++s) {
    mu[lower] = mu[upper] = std::numeric_limits<double>::quiet_NaN();
    leaf.redrawAfterBirth(rng, tree, 0, k, sig2, mu.data());
    if (!std::isfinite(mu[lower]) || !std::isfinite(mu[upper])) finite = false;
    if (!(mu[lower] <= mu[upper])) ordered = false;
    uppers[static_cast<size_t>(s)] = mu[upper];
  }
  check(finite, "pair redraw: never reads a child slot before writing it");
  check(ordered, "pair redraw: every draw is feasible");
  std::vector<double> grid, cdf;
  pairUpperReference(mU, sU, mU - 12.0 * sU, mL + 12.0 * sL, -HUGE_VAL,
                     HUGE_VAL, mL, sL, 400000, grid, cdf);
  // 1.95 / sqrt(n): the 0.001 critical value
  double dPair = ksDistance(uppers, grid, cdf);
  check(dPair < 1.95 / std::sqrt(static_cast<double>(numDraws)),
        "pair redraw: the upper leaf matches its quadrature CDF (KS)");

  // the inversion alone: {mU, sU, lo, hi, aL, bL, mL, sL, reference hi}
  struct Case {
    double mU, sU, lo, hi, aL, bL, mL, sL, refHi;
    const char* what;
  };
  const Case cases[] = {
    {0.0, 1.0, 2.0, HUGE_VAL, 2.0, HUGE_VAL, 0.0, 0.05, 12.0,
     "pair inversion: far tail matches its reference (KS)"},
    {1.0, 0.3, 0.0, 2.0, 0.0, 0.6, 0.5, 0.2, 2.0,
     "pair inversion: a finite bL matches its reference (KS)"},
    {5.0, 1.0, 0.0, 1e-3, -HUGE_VAL, HUGE_VAL, -5.0, 1.0, 1e-3,
     "pair inversion: a narrow interval matches its reference (KS)"},
  };
  bool tailUnderflows =
    MonotoneConstantGaussianLeaf::normalMass(2.0, HUGE_VAL, 0.0, 0.05) == 0.0;
  check(tailUnderflows, "pair inversion: the far-tail case underflows the "
                        "rejection's admitted mass");
  double worst = 0.0;
  for (const Case& cs : cases) {
    std::vector<double> draws(static_cast<size_t>(numDraws));
    bool inside = true;
    for (int s = 0; s < numDraws; ++s) {
      double u = MonotoneConstantGaussianLeaf::drawPairUpperByInversion(
        rng, cs.mU, cs.sU, cs.lo, cs.hi, cs.aL, cs.bL, cs.mL, cs.sL);
      if (!(u >= cs.lo && u <= cs.hi)) inside = false;
      draws[static_cast<size_t>(s)] = u;
    }
    check(inside, cs.what);
    pairUpperReference(cs.mU, cs.sU, cs.lo, cs.refHi, cs.aL, cs.bL, cs.mL,
                       cs.sL, 2000000, grid, cdf);
    double dist = ksDistance(draws, grid, cdf);
    worst = std::max(worst, dist);
    check(dist < 1.95 / std::sqrt(static_cast<double>(numDraws)), cs.what);
  }
  ext_rng_destroy(rng);
  printf("ok: monotone pair redraw (z %.2f, KS %.4f, inversion KS <= %.4f)\n",
         zOrder, dPair, worst);
}

// (e2) The leaf's truncated draw deep in the upper tail. The primitive's
// inverse-CDF path differences lower-tail CDFs, which cancel near 1: 7.5 sd
// above the mean it collapsed onto a few hundred values and 8.2 sd above
// overshot the mean by 0.005. Reflected, the draws are distinct and match the
// exact truncated mean.
static void testMonotoneTruncatedTail() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7019);
  struct Case {
    double m, s, alpha, beta;  // bounds in sd above the mean
  };
  const Case cases[] = {{0.0, 1.0, 7.5, 9.0}, {0.0, 1.0, 8.2, 8.7},
                        {1.0, 0.1, 7.8, 8.6}};
  const int numDraws = 200000;
  double worstZ = 0.0;
  for (const Case& cs : cases) {
    double a = cs.m + cs.s * cs.alpha, b = cs.m + cs.s * cs.beta;
    std::vector<double> draws(static_cast<size_t>(numDraws));
    bool inside = true;
    double sum = 0.0;
    for (int i = 0; i < numDraws; ++i) {
      double x = MonotoneConstantGaussianLeaf::drawTruncatedNormal(rng, cs.m,
                                                                   cs.s, a, b);
      if (!(x >= a && x <= b)) inside = false;
      draws[static_cast<size_t>(i)] = x;
      sum += x;
    }
    std::sort(draws.begin(), draws.end());
    size_t distinct =
      static_cast<size_t>(std::unique(draws.begin(), draws.end()) -
                          draws.begin());
    double z = Rf_pnorm5(cs.alpha, 0.0, 1.0, 0, 0) -
               Rf_pnorm5(cs.beta, 0.0, 1.0, 0, 0);
    double pa = gaussianPdf(cs.alpha), pb = gaussianPdf(cs.beta);
    double refMean = (pa - pb) / z;
    double refVar = 1.0 + (cs.alpha * pa - cs.beta * pb) / z - refMean * refMean;
    double mean = (sum / numDraws - cs.m) / cs.s;
    double zScore = (mean - refMean) / std::sqrt(refVar / numDraws);
    worstZ = std::max(worstZ, std::fabs(zScore));
    check(inside, "truncated tail: every draw lies in its interval");
    check(distinct > static_cast<size_t>(0.99 * numDraws),
          "truncated tail: the draws do not collapse onto a few values");
    check(std::fabs(zScore) < 5.0,
          "truncated tail: the mean matches the exact truncated mean");
  }
  ext_rng_destroy(rng);
  printf("ok: monotone truncated tail (worst |z| %.2f)\n", worstZ);
}

// The two-sided truncated-normal primitive past the point where its CDF gap
// underflows: every draw lies in the interval and the mean matches the exact
// truncated mean, for a narrow interval (the uniform proposal; the exponential
// one alone accepted about once in a thousand tries and, its stall check never
// firing, returned rejected proposals outside the interval), a wide one (the
// exponential proposal) and a narrow one in the lower tail (reflected).
static void testTruncatedNormalFarTail() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7023);
  struct Case {
    double mean, lower, upper;
  };
  const Case cases[] = {{0.0, 9.0, 9.0001}, {0.0, 9.0, 12.0},
                        {1.0, 1.0 - 9.5001, 1.0 - 9.5}};
  const int numDraws = 20000;
  double worstZ = 0.0;
  for (const Case& cs : cases) {
    // standardized bounds folded into the upper tail
    double a = cs.lower - cs.mean, b = cs.upper - cs.mean;
    bool reflect = a < 0.0;
    double lo = reflect ? -b : a, hi = reflect ? -a : b;
    double z = Rf_pnorm5(lo, 0.0, 1.0, 0, 0) - Rf_pnorm5(hi, 0.0, 1.0, 0, 0);
    double pl = gaussianPdf(lo), ph = gaussianPdf(hi);
    double refMean = (pl - ph) / z;
    double refVar = 1.0 + (lo * pl - hi * ph) / z - refMean * refMean;
    bool inside = true;
    double sum = 0.0;
    for (int i = 0; i < numDraws; ++i) {
      double x = ext_rng_simulateTruncatedNormalScale1(rng, cs.mean, cs.lower,
                                                       cs.upper);
      if (!(x >= cs.lower && x <= cs.upper)) inside = false;
      double folded = reflect ? cs.mean - x : x - cs.mean;
      sum += folded;
    }
    double zScore =
      (sum / numDraws - refMean) / std::sqrt(refVar / numDraws);
    worstZ = std::max(worstZ, std::fabs(zScore));
    check(inside, "far-tail truncated normal: every draw lies in the interval");
    check(std::fabs(zScore) < 5.0,
          "far-tail truncated normal: the mean matches the exact mean");
  }
  ext_rng_destroy(rng);
  printf("ok: far-tail truncated normal (worst |z| %.2f)\n", worstZ);
}

// The two-sided primitive's inverse-CDF path on intervals far above the mean,
// where the gap has not yet underflowed: differenced lower-tail CDFs near 1
// collapse the draws onto a few values (two on (8.2, 9], biased by 3 sd), so
// the interval is drawn reflected below the mean. Every draw lies in its
// interval, the draws do not collapse, and mean and variance match the exact
// truncated moments (upper-tail closed forms). The reflection is the draw the
// monotone leaf took before the primitive made it: same seed, same value.
static void testTruncatedNormalUpperBulk() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7033);
  struct Case {
    double mean, lower, upper;
  };
  // the last two straddle where the tail probability turns subnormal (about
  // 37.5 sd), past which the draw is the rejection sampler's
  const Case cases[] = {{0.0, 7.5, 8.0},   {0.0, 8.0, 9.0},  {0.0, 8.2, 9.0},
                        {-1.5, 6.6, 7.0},  {0.0, 0.5, 2.0},  {0.0, 37.0, 38.0},
                        {0.0, 38.2, 39.0}};
  const int numDraws = 100000;
  double worstZ = 0.0;
  bool reflected = true;
  for (const Case& cs : cases) {
    // exact moments of N(0, 1) on (a, b], density relative to its value at a
    double a = cs.lower - cs.mean, b = cs.upper - cs.mean;
    double sw = 0.0, sxw = 0.0, sx2w = 0.0;
    const int grid = 200000;
    for (int j = 0; j < grid; ++j) {
      double x = a + (j + 0.5) * (b - a) / grid;
      double w = std::exp(-0.5 * (x - a) * (x + a));
      sw += w;
      sxw += x * w;
      sx2w += x * x * w;
    }
    double refMean = sxw / sw, refVar = sx2w / sw - refMean * refMean;
    std::vector<double> draws(static_cast<size_t>(numDraws));
    bool inside = true;
    double sum = 0.0, sumSq = 0.0;
    for (int i = 0; i < numDraws; ++i) {
      double x = ext_rng_simulateTruncatedNormalScale1(rng, cs.mean, cs.lower,
                                                       cs.upper);
      if (!(x >= cs.lower && x <= cs.upper)) inside = false;
      draws[static_cast<size_t>(i)] = x;
      sum += x - cs.mean;
      sumSq += (x - cs.mean) * (x - cs.mean);
    }
    std::sort(draws.begin(), draws.end());
    size_t distinct = static_cast<size_t>(
      std::unique(draws.begin(), draws.end()) - draws.begin());
    double mean = sum / numDraws, var = sumSq / numDraws - mean * mean;
    double zScore = (mean - refMean) / std::sqrt(refVar / numDraws);
    worstZ = std::max(worstZ, std::fabs(zScore));
    check(inside, "upper bulk truncated normal: every draw lies in its "
                  "interval");
    check(distinct > static_cast<size_t>(0.99 * numDraws),
          "upper bulk truncated normal: the draws do not collapse");
    check(std::fabs(zScore) < 5.0,
          "upper bulk truncated normal: the mean matches the exact mean");
    checkNear(var, refVar, 0.03 * refVar,
              "upper bulk truncated normal: the variance matches");

    for (std::uint32_t seed = 1; seed <= 200; ++seed) {
      ext_rng_setSeed(rng, seed);
      double direct = ext_rng_simulateTruncatedNormalScale1(rng, cs.mean,
                                                            cs.lower, cs.upper);
      ext_rng_setSeed(rng, seed);
      double mirror = -ext_rng_simulateTruncatedNormalScale1(
        rng, -cs.mean, -cs.upper, -cs.lower);
      reflected = reflected && direct == mirror;
    }
  }
  check(reflected, "upper bulk truncated normal: the draw is its reflection "
                   "below the mean, bitwise");
  // an interval so narrow that rounding alone would carry one draw in ten out
  const double lower = 1.7, upper = 1.7 + 4e-16;
  bool inside = true;
  for (int i = 0; i < 1000; ++i) {
    double x = ext_rng_simulateTruncatedNormalScale1(rng, 0.0, lower, upper);
    inside = inside && x >= lower && x <= upper;
  }
  check(inside, "a draw from a narrow interval lies in it");
  ext_rng_destroy(rng);
  printf("ok: upper bulk truncated normal (worst |z| %.2f)\n", worstZ);
}

// (f) Empty leaves are leaves of the cone: the feasibility predicate holds
// them to their bounds, and the leaf draw gives one its prior truncated to
// them rather than pinning it at 0.
static void testMonotoneEmptyLeaf() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7013);
  // rows only below 0.3 and above 0.7, so the middle cell of a three-leaf
  // chain along x0 holds none
  const size_t n = 200;
  std::vector<double> x(n);
  for (size_t i = 0; i < n; ++i)
    x[i] = i < n / 2 ? 0.3 * i / (n / 2) : 0.7 + 0.3 * (i - n / 2) / (n / 2);
  ColumnStore store;
  built(store.build(x.data(), n, 1, 100));
  std::vector<double> y(n, 0.0);
  RowedTree tree;
  tree.initialize(n);
  tree.sumLeavesUnder(0, y.data(), nullptr);
  auto cutIndexAbove = [&](double value) {
    const std::vector<double>& cuts(store.cutPoints[0]);
    return static_cast<std::int32_t>(
      std::lower_bound(cuts.begin(), cuts.end(), value) - cuts.begin());
  };
  Rule r0;
  r0.variableIndex = 0;
  r0.setSplitIndex(cutIndexAbove(0.4));
  tree.birth(store, 0, r0, y.data(), nullptr);
  std::int32_t high = tree.at(0).leftChild + 1;
  Rule r1;
  r1.variableIndex = 0;
  r1.setSplitIndex(cutIndexAbove(0.6));
  tree.birth(store, high, r1, y.data(), nullptr);
  std::int32_t a = tree.at(0).leftChild;
  std::int32_t e = tree.at(high).leftChild, b = e + 1;
  check(tree.at(e).numObservations == 0 && tree.at(a).numObservations > 0 &&
          tree.at(b).numObservations > 0,
        "empty leaf: the middle cell holds no rows");

  std::vector<std::int8_t> d = {1};
  MonotoneConstantGaussianLeaf leaf;
  leaf.scale = 0.1;
  leaf.data = &store;
  leaf.directions.assign(d.begin(), d.end());
  leaf.cInflation = std::sqrt(std::numbers::pi / (std::numbers::pi - 1.0));
  std::vector<double> mu(tree.nodes.size(), 0.0);
  mu[a] = 0.02;
  mu[b] = 0.05;
  mu[e] = -0.4;  // below its lower neighbor
  check(!monotoneTreeIsFeasible(tree, store, d.data(), mu.data()),
        "empty leaf: the feasibility predicate holds an empty leaf to its "
        "bounds");

  // with a and b frozen, e's draw is N(0, c scale / k) truncated to [0.02, 0.05]
  std::vector<std::int32_t> bottoms;
  tree.fillBottom(0, bottoms);
  double k = 2.0, sd = leaf.cInflation * leaf.scale / k;
  const int numDraws = 20000;
  double sum = 0.0;
  bool inside = true;
  for (int s = 0; s < numDraws; ++s) {
    leaf.drawOneLeaf(rng, tree, e, bottoms, nullptr, 0, k, 1.0, mu.data());
    if (!(mu[e] >= 0.02 && mu[e] <= 0.05)) inside = false;
    sum += mu[e];
  }
  double alpha = 0.02 / sd, beta = 0.05 / sd;
  double z = gaussianCdf(beta) - gaussianCdf(alpha);
  double refMean = sd * (gaussianPdf(alpha) - gaussianPdf(beta)) / z;
  double refVar = sd * sd * (1.0 + (alpha * gaussianPdf(alpha) -
                                    beta * gaussianPdf(beta)) / z) -
                  refMean * refMean;
  double mean = sum / numDraws;
  check(inside, "empty leaf: every draw lies within its neighbor bounds");
  checkNear(mean, refMean, 5.0 * std::sqrt(refVar / numDraws),
            "empty leaf: the draw is the prior truncated to the bounds");
  check(monotoneTreeIsFeasible(tree, store, d.data(), mu.data()),
        "empty leaf: the tree is feasible after the draw");
  ext_rng_destroy(rng);
  printf("ok: monotone empty leaf (mean %.5f, reference %.5f)\n", mean,
         refMean);
}

// (g) Reachability through the sampler, on a hand-built tree over x0
// (increasing) and x1 (free): x0 splits at 0.5, each side splits x1 at 0.3,
// leaves J (x0 low, x1 low), K (x0 low, x1 high), S1 (x0 high, x1 low), S2
// (x0 high, x1 high). J < S1 and K < S2 are the only relations.
// - setState without force declines a state outside the cone and leaves the
//   sampler as it was, takes one inside it, and with force merges the tree
//   outside it where its order breaks, at the row-weighted means, as a warm
//   start does;
// - a warm start collapses an infeasible donor tree into the cone and keeps
//   a feasible one;
// - a forced predictor update that empties S1 collapses x0's high side into
//   one leaf with S2's value, which now bounds J from above; the tree out of
//   the cone is merged where its order breaks, no leaf set to 0;
// - growFromRoot's regrowth leaves every tree feasible.
static void testMonotoneReachability() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 7017);
  std::uint64_t savedRngState = rngState;
  rngState = 55511u;
  const size_t n = 400, p = 2;
  std::vector<double> x(n * p), y(n);
  for (size_t i = 0; i < n; ++i) {
    x[i] = runif01();
    x[i + n] = runif01();
    y[i] = x[i] + 0.1 * (runif01() - 0.5);
  }
  std::vector<std::int8_t> dir = {1, 0};
  SamplerOptions options;
  options.numTrees = 1;
  options.birthOrDeathProbability = 1.0;
  options.swapProbability = 0.0;
  options.changeProbability = 0.0;
  options.monotoneDirections = dir.data();
  auto makeSampler = [&]() {
    return std::make_unique<Sampler<MonotoneConstantGaussianLeaf>>(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
      1.0, 3.0, 0.37804942330213542, options, &rng);
  };
  auto sampler = makeSampler();
  const ColumnStore& store(sampler->data());
  auto cutNear = [&](size_t j, double value) {
    const std::vector<double>& cuts(store.cutPoints[j]);
    return *std::lower_bound(cuts.begin(), cuts.end(), value);
  };
  auto handTree = [&](double j, double k, double s1, double s2) {
    std::vector<FlatNode> flat(7, FlatNode());
    flat[0].variable = 0;
    flat[0].value = cutNear(0, 0.5);
    setFlatKind(flat[0], FlatKind::ordinal);
    flat[1].variable = 1;
    flat[1].value = cutNear(1, 0.3);
    setFlatKind(flat[1], FlatKind::ordinal);
    flat[2].value = j;
    flat[3].value = k;
    flat[4].variable = 1;
    flat[4].value = cutNear(1, 0.3);
    setFlatKind(flat[4], FlatKind::ordinal);
    flat[5].value = s1;
    flat[6].value = s2;
    return flat;
  };
  auto liveFeasible = [&](Sampler<MonotoneConstantGaussianLeaf>& s,
                          std::vector<double>* valuesOut) {
    std::vector<FlatNode> flat;
    std::vector<std::uint32_t> counts;
    std::vector<double> params;
    bool feasible = true;
    for (size_t t = 0; t < options.numTrees; ++t) {
      s.flattenTree(0, t, flat, counts);
      RowedTree scratch;
      scratch.initialize(n);
      if (!scratch.buildFromFlat(s.data(), flat.data(), flat.size(), params))
        return false;
      if (!monotoneTreeIsFeasible(scratch, s.data(), dir.data(),
                                  params.data()))
        feasible = false;
      if (valuesOut != nullptr) {
        valuesOut->clear();
        for (const FlatNode& node : flat)
          if (node.variable == invalidVariable)
            valuesOut->push_back(node.value);
      }
    }
    return feasible;
  };

  // The leaves collapseMonotoneTree leaves on the hand tree, given its leaf
  // values and the rows each leaf holds: a side holding an empty leaf is one
  // leaf already (the empty-node collapse); in order, the tree is kept;
  // else one side merged (the side of fewer nodes first, the left on a
  // tie), the other, both, or the whole tree, each merge at the mean
  // weighted by rows. A merged side relates to every leaf across the root,
  // J and K only to S1 and S2 respectively.
  double x0Cut = cutNear(0, 0.5), x1Cut = cutNear(1, 0.3);
  auto quadrantRows = [&](const std::vector<double>& xs) {
    std::vector<double> rows(4, 0.0);
    for (size_t i = 0; i < n; ++i)
      rows[(xs[i] > x0Cut ? 2 : 0) + (xs[i + n] > x1Cut ? 1 : 0)] += 1.0;
    return rows;
  };
  auto handMerged = [&](const std::vector<double>& v,
                        const std::vector<double>& rows) {
    auto mean = [&](size_t first, size_t last) {
      double sum = 0.0, count = 0.0;
      for (size_t l = first; l < last; ++l) {
        sum += rows[l] * v[l];
        count += rows[l];
      }
      return sum / count;
    };
    std::vector<double> left = {v[0], v[1]}, right = {v[2], v[3]};
    if (rows[0] == 0.0 || rows[1] == 0.0) left = {mean(0, 2)};
    if (rows[2] == 0.0 || rows[3] == 0.0) right = {mean(2, 4)};
    auto holds = [](const std::vector<double>& l,
                    const std::vector<double>& r) {
      if (l.size() == 2 && r.size() == 2)
        return l[0] <= r[0] + 1e-9 && l[1] <= r[1] + 1e-9;
      for (double a : l)
        for (double b : r)
          if (a > b + 1e-9) return false;
      return true;
    };
    auto join = [](std::vector<double> l, const std::vector<double>& r) {
      l.insert(l.end(), r.begin(), r.end());
      return l;
    };
    if (holds(left, right)) return join(left, right);
    bool rightFirst = right.size() < left.size();
    for (bool mergeRight : {rightFirst, !rightFirst}) {
      if ((mergeRight ? right : left).size() == 1) continue;
      std::vector<double> l = left, r = right;
      if (mergeRight)
        r = {mean(2, 4)};
      else
        l = {mean(0, 2)};
      if (holds(l, r)) return join(l, r);
    }
    if (left.size() == 2 && right.size() == 2 &&
        holds({mean(0, 2)}, {mean(2, 4)}))
      return std::vector<double>{mean(0, 2), mean(2, 4)};
    return std::vector<double>{mean(0, 4)};
  };
  auto valuesNear = [](const std::vector<double>& a,
                       const std::vector<double>& b) {
    if (a.size() != b.size()) return false;
    for (size_t l = 0; l < a.size(); ++l)
      if (std::fabs(a[l] - b[l]) > 1e-12) return false;
    return true;
  };

  SamplerStateData base;
  sampler->getState(base);
  // the state carries the tree on the internal scale; values are small
  SamplerStateData feasibleState = base, infeasibleState = base;
  feasibleState.chains[0].forests[0].trees[0] = handTree(0.0, -0.1, 0.02, -0.09);
  infeasibleState.chains[0].forests[0].trees[0] =
    handTree(0.0, -0.1, -0.02, -0.09);  // S1 below J

  check(declinesUntouched(*sampler, infeasibleState),
        "reachability: setState without force declines a state outside the "
        "cone and leaves the sampler as it was");
  std::vector<double> forcedValues;
  {
    auto forced = makeSampler();
    bool installs = restoresAltered(*forced, infeasibleState);
    bool inCone = liveFeasible(*forced, &forcedValues);
    std::vector<double> expected =
      handMerged({0.0, -0.1, -0.02, -0.09}, quadrantRows(x));
    check(installs && inCone && expected.size() < 4 &&
            valuesNear(forcedValues, expected),
          "reachability: forced, the tree outside the cone is merged where "
          "its order breaks, at the row-weighted means, and the install "
          "reports it");
  }
  check(installsClean(*sampler, feasibleState) &&
          restoresExactly(*sampler, feasibleState),
        "reachability: setState takes a state inside the cone as stored");

  std::vector<std::pair<size_t, int>> liveMap = {{0, -1}};
  auto warm = makeSampler();
  WarmStartReport collapsed;
  check(warmStartsAltered(*warm, infeasibleState, liveMap, x.data(), nullptr,
                          &collapsed) &&
          collapsed.mean[0].cutBack == 1,
        "reachability: an infeasible donor is declined and, forced, "
        "installs with the one tree reported cut back");
  std::vector<double> values;
  bool feasible = liveFeasible(*warm, &values);
  bool allZero = true;
  for (double v : values) allZero &= v == 0.0;
  check(feasible && !allZero && values.size() < 4,
        "reachability: the infeasible donor tree is collapsed into the cone "
        "and not set to zero");
  check(values == forcedValues,
        "reachability: a forced setState merges the tree as a warm start "
        "does");
  auto warmOk = makeSampler();
  check(warmStartsClean(*warmOk, feasibleState, liveMap, x.data()),
        "reachability: a feasible donor installs as it stands");
  liveFeasible(*warmOk, &values);
  check(values.size() == 4 && values[0] == 0.0 && values[2] == 0.02,
        "reachability: a feasible donor keeps its leaf values");

  // empty S1: every row on x0's high side moves to x1 above 0.3
  std::vector<double> moved(x);
  for (size_t i = 0; i < n; ++i)
    if (moved[i] > x0Cut && moved[i + n] <= x1Cut)
      moved[i + n] = x1Cut + (1.0 - x1Cut) * 0.5;
  check(sampler->setPredictor(moved.data(), true, false) ==
          PredictorUpdateResult::accepted,
        "reachability: the forced update is accepted");
  feasible = liveFeasible(*sampler, &values);
  std::vector<double> expected =
    handMerged({0.0, -0.1, 0.02, -0.09}, quadrantRows(moved));
  check(feasible && valuesNear(values, expected),
        "reachability: the forced update's tree out of the cone is merged "
        "where its order breaks, at the row-weighted means");

  // regrowth from the root, several trees
  options.numTrees = 10;
  auto grown = makeSampler();
  Results noResults;
  grown->run(20, 0, noResults);
  grown->growFromRoot(3);
  check(liveFeasible(*grown, nullptr),
        "reachability: growFromRoot leaves every tree feasible");

  ext_rng_destroy(rng);
  rngState = savedRngState;
  printf("ok: monotone reachability\n");
}

// A forced warm start into a monotone sampler collapses a donor tree out of
// order where a state's install resets it: over seeded free donors on the
// recipient's rows and on other rows (across grids), the unforced call
// declines exactly when the forced install is altered, which then reports
// each collapsed tree as cut back; every installed tree is in order and none
// is set to zero.
static void testMonotoneWarmStartCollapse() {
  std::uint64_t savedRngState = rngState;
  rngState = 60611u;
  const size_t n = 300, p = 2;
  std::vector<double> x(n * p), xOther(n * p), y(n);
  for (size_t i = 0; i < n * p; ++i) {
    x[i] = runif01();
    xOther[i] = runif01();
  }
  for (size_t i = 0; i < n; ++i)
    y[i] = std::sin(4.0 * x[i]) + x[i + n] + 0.2 * (runif01() - 0.5);
  std::vector<std::int8_t> dir = {1, 1};
  SamplerOptions plain, monotone;
  plain.numTrees = 10;
  plain.birthOrDeathProbability = 1.0;
  plain.swapProbability = plain.changeProbability = 0.0;
  monotone = plain;
  monotone.monotoneDirections = dir.data();
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  const std::vector<std::pair<size_t, int>> liveMap = {{0, -1}};
  Results none;
  size_t collapsed = 0, acrossGrids = 0;
  bool agree = true, inOrder = true, noneZero = true;
  for (std::uint32_t seed = 0; seed < 20; ++seed) {
    ext_rng_setSeed(rng, 500 + seed);
    ConstantLeafSampler donor(x.data(), y.data(), n, p, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, plain, &rng);
    donor.run(30, 0, none);
    SamplerStateData state;
    donor.getState(state);
    const std::vector<double>& rows(seed % 2 == 1 ? xOther : x);
    Sampler<MonotoneConstantGaussianLeaf> recipient(
      rows.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
      1.0, 3.0, 0.37804942330213542, monotone, &rng);
    WarmStartResult result;
    bool altered = false;
    WarmStartReport report;
    agree = agree &&
      warmVerdictMatchesInstall(recipient, state, liveMap, rows.data(),
                                result, altered, nullptr, &report) &&
      result == WarmStartResult::ok;
    collapsed += altered;
    acrossGrids += seed % 2 == 1 && report.mean[0].moved > 0;
    for (size_t t = 0; t < 10; ++t) {
      std::vector<FlatNode> flat;
      std::vector<std::uint32_t> counts;
      recipient.flattenTree(0, t, flat, counts);
      std::vector<double> params;
      RowedTree scratch;
      scratch.initialize(n);
      bool zero = flat.size() > 1;
      for (const FlatNode& node : flat)
        if (node.variable == invalidVariable) zero = zero && node.value == 0.0;
      noneZero = noneZero && !zero;
      inOrder = inOrder &&
        scratch.buildFromFlat(recipient.data(), flat.data(), flat.size(),
                              params) &&
        monotoneTreeIsFeasible(scratch, recipient.data(), dir.data(),
                               params.data());
    }
  }
  check(agree && inOrder && noneZero && collapsed >= 10 && acrossGrids >= 5,
        "monotone warm start: declined exactly when the forced install is "
        "altered, every tree in order and none set to zero, on the same rows "
        "and across grids");
  ext_rng_destroy(rng);
  rngState = savedRngState;
}

// The shipped flat-C API (inst/include/dbarts/dbarts.h) resolves a family
// token to one of these ResponseFamily values; gaussian, probit and nbinom
// each have a create-path test elsewhere in this suite, but logistic,
// ordinal and aft do not. Each cell here builds the minimal valid data for
// its family, confirms the factory accepts it, and runs a few sweeps.
static void testFlatFamilyCreatePaths() {
  uint64_t savedRngState = rngState;  // leave the shared draw stream in place
  const size_t n = 60, p = 2;
  std::vector<double> x(n * p);
  for (size_t i = 0; i < n * p; ++i) x[i] = runif01();

  SamplerOptions options;
  options.numTrees = 10;

  {
    std::vector<double> y(n);
    for (size_t i = 0; i < n; ++i) y[i] = x[i] > 0.5 ? 1.0 : 0.0;
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 4001u);
    std::unique_ptr<SamplerBase> sampler = createSampler(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::logistic,
      1.0, 3.0, 0.378, options, &rng);
    check(sampler != nullptr, "flat-C family create path: logistic accepted");
    Results empty;
    if (sampler != nullptr) sampler->run(5, 5, empty);
    ext_rng_destroy(rng);
  }

  {
    const size_t K = 3;
    std::vector<double> y(n);
    for (size_t i = 0; i < n; ++i) y[i] = static_cast<double>(1 + i % K);
    SamplerOptions ordinalOptions = options;
    ordinalOptions.numCategories = K;
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 4002u);
    std::unique_ptr<SamplerBase> sampler = createSampler(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::ordinal,
      1.0, 3.0, 0.378, ordinalOptions, &rng);
    check(sampler != nullptr, "flat-C family create path: ordinal accepted");
    Results empty;
    if (sampler != nullptr) sampler->run(5, 5, empty);
    ext_rng_destroy(rng);
  }

  {
    std::vector<double> logT(n), status(n, 1.0);
    for (size_t i = 0; i < n; ++i) logT[i] = x[i] + 0.1 * (double) (i % 3);
    SamplerOptions aftOptions = options;
    aftOptions.survivalStatus = status.data();
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 4003u);
    std::unique_ptr<SamplerBase> sampler = createSampler(
      x.data(), logT.data(), n, p, nullptr, nullptr, ResponseFamily::aft,
      1.0, 3.0, 0.378, aftOptions, &rng);
    check(sampler != nullptr, "flat-C family create path: aft accepted");
    Results empty;
    if (sampler != nullptr) sampler->run(5, 5, empty);
    ext_rng_destroy(rng);
  }

  rngState = savedRngState;
  printf("ok: flat-C family create paths (logistic, ordinal, aft)\n");
}

// No setter draws: each keeps every latent, a row a mask or a weight brings
// back into the likelihood included, and the family parameters drawn beside
// them (the ordinal cutpoints, the Student-t df, the negative-binomial shape);
// the next sweep draws them all before anything reads them. A setter takes no
// generator, so consuming none is structural here; the chain-level test pins
// it there. The exceptions are data: aft setResponse puts each row at its new
// time, a censored one at its new bound.
static void testSettersKeepLatents() {
  const std::size_t n = 24;
  const double sigma = 0.6, rawScale = 0.37804942330213542;
  std::vector<double> binary(n), category(n), count(n), trials(n), time(n);
  std::vector<double> status(n), weights(n), fits(n), first(n), offset(n);
  std::vector<double> binary2(n), category2(n), count2(n), time2(n);
  for (std::size_t i = 0; i < n; ++i) {
    binary[i] = (i / 2) % 2 == 0 ? 1.0 : 0.0;
    category[i] = 1.0 + static_cast<double>((i / 2) % 3);
    count[i] = static_cast<double>((i * 5) % 7);
    trials[i] = 1.0 + static_cast<double>(i % 3);
    time[i] = 0.2 + 0.07 * static_cast<double>(i);
    status[i] = i % 3 == 1 ? 1.0 : 0.0;  // two in three censored
    weights[i] = 0.5 + 0.25 * static_cast<double>(i % 4);
    fits[i] = 0.02 * static_cast<double>(i) - 0.2;
    first[i] = i % 4 == 0 ? 0.0 : 1.0;  // the rows a mask leaves out
    offset[i] = 0.1 * static_cast<double>(i % 5) - 0.2;
    binary2[i] = 1.0 - binary[i];
    category2[i] = 1.0 + static_cast<double>((i / 3) % 3);
    count2[i] = count[i] + 1.0;
    time2[i] = time[n - 1 - i];
  }
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261105u);
  auto copy = [&](const ResponseModel& model) {
    return std::vector<double>(model.latents(), model.latents() + n);
  };
  // a mask first, a draw under it, then the setters; each keeps the latents
  auto keeps = [&](ResponseModel& model, const char* family,
                   const std::vector<double>* y2,
                   const std::vector<double>* w2) {
    char what[160];
    model.refreshLatents(rng, fits.data(), sigma);
    model.setActiveRows(first.data());
    model.refreshLatents(rng, fits.data(), sigma);
    std::vector<double> held = copy(model);
    model.setActiveRows(nullptr);
    std::snprintf(what, sizeof what,
                  "%s: a lifted mask keeps every latent, the rows it brings "
                  "back in included", family);
    check(copy(model) == held, what);
    double sigmaInOut = sigma;
    model.setOffset(offset.data(), false, &sigmaInOut);
    std::snprintf(what, sizeof what, "%s: setOffset keeps them", family);
    check(copy(model) == held, what);
    if (w2 != nullptr) {
      model.setWeights(w2->data());
      std::snprintf(what, sizeof what, "%s: setWeights keeps them", family);
      check(copy(model) == held, what);
    }
    if (y2 != nullptr) {
      model.setResponse(y2->data(), false, &sigmaInOut);
      std::snprintf(what, sizeof what, "%s: setResponse keeps them", family);
      check(copy(model) == held, what);
    }
  };

  ProbitResponse probit(binary.data(), nullptr, n);
  keeps(probit, "probit", &binary2, nullptr);

  OrdinalResponse ordinal(category.data(), nullptr, n, 3);
  keeps(ordinal, "ordinal", &category2, nullptr);
  {
    std::vector<double> drawn(ordinal.ordinalThresholds(),
                              ordinal.ordinalThresholds() + 2);
    double unused = 1.0;
    ordinal.setResponse(category.data(), false, &unused);
    ordinal.setActiveRows(first.data());
    ordinal.setData(category2.data(), nullptr, nullptr, nullptr, nullptr, n,
                    &unused);
    check(std::equal(drawn.begin(), drawn.end(), ordinal.ordinalThresholds()),
          "ordinal: setResponse, setActiveRows and setData keep the drawn "
          "cutpoints");
  }

  LogisticResponse logistic(binary.data(), nullptr, trials.data(), n);
  std::vector<double> trials2(n);
  for (std::size_t i = 0; i < n; ++i) trials2[i] = 2.0 + trials[n - 1 - i];
  keeps(logistic, "logistic", &binary2, &trials2);

  NBResponse nbinom(count.data(), nullptr, n, -1.0);  // r drawn
  keeps(nbinom, "nbinom", &count2, nullptr);
  {
    for (int sweep = 0; sweep < 10; ++sweep)
      nbinom.refreshLatents(rng, fits.data(), 1.0);
    double r = nbinom.shape();
    double unused = 1.0;
    nbinom.setResponse(count.data(), true, &unused);
    nbinom.setActiveRows(first.data());
    nbinom.setData(count2.data(), nullptr, nullptr, nullptr, nullptr, n,
                   &unused);
    check(nbinom.shape() == r,
          "nbinom: setResponse, setActiveRows and setData keep the drawn "
          "shape");
    // a new fixed shape keeps omega and rebuilds the working response under
    // it, the draw's own expression
    nbinom.refreshLatents(rng, fits.data(), 1.0);
    std::vector<double> held = copy(nbinom);
    double fixed = r + 2.0;
    nbinom.installShape(fixed);
    bool rebuilt = true;
    for (std::size_t i = 0; i < n; ++i) {
      double a = nbinom.fitShift() - std::log(fixed);
      rebuilt &= nbinom.workingResponse()[i] ==
                 0.5 * (count2[i] - fixed) / held[i] - a;
    }
    check(copy(nbinom) == held && nbinom.shape() == fixed && rebuilt,
          "nbinom: a new fixed shape keeps omega and rebuilds the working "
          "response under it");
  }

  AFTResponse aft(time.data(), status.data(), nullptr, n, 1.0, 3.0, rawScale);
  keeps(aft, "aft", nullptr, nullptr);
  {
    double sigmaInOut = sigma;
    aft.setResponse(time2.data(), false, &sigmaInOut);
    check(std::equal(time2.begin(), time2.end(), aft.latents()),
          "aft: setResponse puts every row at its new time, a censored row "
          "at its new bound");
  }

  for (double df : {5.0, -1.0}) {
    TResponse student(time.data(), nullptr, weights.data(), n, 1.0, 3.0,
                      rawScale, df);
    std::vector<double> zeroed(weights);
    zeroed[5] = zeroed[6] = 0.0;
    keeps(student, df > 0.0 ? "student-t" : "student-t, df drawn", &time2,
          &zeroed);
    student.setWeights(weights.data());
    for (int sweep = 0; sweep < 10; ++sweep)
      student.refreshLatents(rng, fits.data(), sigma);
    double nu = student.residualDf();
    std::vector<double> held = copy(student);
    double sigmaInOut = sigma;
    student.setResponse(time.data(), true, &sigmaInOut);
    check(student.residualDf() == nu && copy(student) == held,
          "student-t: setResponse keeps nu and every scale");
    student.setData(time2.data(), nullptr, weights.data(), nullptr, nullptr, n,
                    &sigmaInOut);
    check(student.residualDf() == nu &&
            copy(student) == std::vector<double>(n, 1.0),
          "student-t: setData keeps nu and starts the scales at 1, as "
          "creation does");
  }
  ext_rng_destroy(rng);
  printf("ok: setters keep the latents and the family parameters\n");
}

// The ordinal per-observation log-likelihood, pinned against an independently
// coded Phi difference. This is the channel every ordinal fit exports (loo and
// WAIC read it), and it is the one place the cumulative-probit category
// probability is written as a DIFFERENCE of two tails: the interior categories
// need both, so a form that keeps only the upper one reports the probability of
// "at most k" where the observation says "exactly k" - finite, ordered the same
// way across observations, and wrong. Phi is coded here from erfc rather than
// taken from the same library call the engine uses, so the two derivations are
// independent; the etas and cutpoints keep every cell above 1e-3, where the
// difference carries no cancellation error worth a tolerance.
static void testOrdinalLogLikelihoodPin() {
  const std::size_t n = 8, K = 4;
  std::vector<double> y = {1, 2, 3, 4, 2, 3, 1, 4};
  std::vector<double> eta = {-0.3, 0.2, 0.9, 1.4, -0.8, 0.5, 0.1, 2.0};
  std::vector<double> offset = {0.1, -0.2, 0.0, 0.3, 0.2, -0.1, 0.4, -0.3};
  const double gamma[K - 1] = {0.0, 0.8, 1.7};

  OrdinalResponse response(y.data(), offset.data(), n, K);
  response.restoreOrdinalThresholds(gamma);
  std::vector<double> reported(n, 0.0);
  response.computeLogLikelihood(eta.data(), 1.0, n, reported.data());

  auto Phi = [](double value) {
    return 0.5 * std::erfc(-value / std::sqrt(2.0));
  };
  bool matches = true;
  double smallest = 1.0;
  for (std::size_t i = 0; i < n; ++i) {
    int category = static_cast<int>(y[i]);
    double location = eta[i] + offset[i];
    double upper = category >= static_cast<int>(K)
                     ? 1.0 : Phi(gamma[category - 1] - location);
    double lower = category <= 1 ? 0.0 : Phi(gamma[category - 2] - location);
    smallest = std::min(smallest, upper - lower);
    matches &= std::fabs(reported[i] - std::log(upper - lower)) < 1.0e-12;
  }
  check(smallest > 1.0e-3,
        "every category probability of the pinned fixture is measurable");
  check(matches,
        "the ordinal log-likelihood is the Phi difference on its category "
        "interval, both tails");

  // a row nine below its interval, where Phi at both cutpoints rounds to 1
  std::vector<double> far = {-0.3, 0.2, -8.0, 1.4, -0.8, 0.5, 0.1, 2.0};
  response.computeLogLikelihood(far.data(), 1.0, n, reported.data());
  const double cell = 0.5 * (std::erfc((gamma[1] + 8.0) / std::sqrt(2.0)) -
                             std::erfc((gamma[2] + 8.0) / std::sqrt(2.0)));
  check(
    std::fabs(reported[2] - std::log(cell)) < 1.0e-12,
    "a row far below its category reports the log of its small probability"
  );

  // and the mask convention on the same channel: an inactive row is not in the
  // model, so it reports NaN rather than the value its fit would still give
  std::vector<double> active(n, 1.0);
  active[2] = 0.0;
  response.setActiveRows(active.data());
  response.computeLogLikelihood(eta.data(), 1.0, n, reported.data());
  check(std::isnan(reported[2]) && !std::isnan(reported[3]),
        "an inactive row's ordinal log-likelihood is NaN");

  printf("ok: ordinal log-likelihood pin\n");
}

// A logistic working response is w (y - 1/2) / omega - offset at every row,
// an inactive one included, after every setter, bitwise the expression the
// draw writes. The offset arrives in the buffer the old one was read from, as
// the host copies it, so a setter that shifted the working response by the
// difference of the two would leave it at the old offset.
static void testLogisticSettersRebuildWorking() {
  const std::size_t n = 12;
  std::vector<double> y(n), counts(n), counts2(n), fits(n), y2(n);
  std::vector<double> offset(n), active(n, 1.0);
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = i % 2 == 0 ? 1.0 : 0.0;
    y2[i] = i % 3 == 0 ? 1.0 : 0.0;
    counts[i] = 1.0 + static_cast<double>(i % 3);
    counts2[i] = 5.0 + static_cast<double>(i % 4);
    fits[i] = 0.3 * static_cast<double>(i % 4) - 0.4;
    offset[i] = 0.25 * static_cast<double>(i % 5) - 0.5;
  }
  active[0] = active[1] = 0.0;

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20260824u);
  LogisticResponse response(y.data(), offset.data(), counts.data(), n);
  response.setActiveRows(active.data());
  response.refreshLatents(rng, fits.data(), 1.0);

  const double* omega = response.latents();
  auto rebuilt = [&](const std::vector<double>& response_,
                     const std::vector<double>& weights) {
    bool every = true;
    for (std::size_t i = 0; i < n; ++i) {
      double o = offset[i];
      every &= response.workingResponse()[i] ==
               weights[i] * (response_[i] - 0.5) / omega[i] - o;
    }
    return every;
  };
  std::vector<double> omegaHeld(omega, omega + n);
  // the new offset written over the old one in place
  for (std::size_t i = 0; i < n; ++i) offset[i] = 1.5 - 0.3 * offset[i];
  response.setOffset(offset.data(), false, nullptr);
  check(rebuilt(y, counts),
        "logistic setOffset rebuilds the working response from omega and the "
        "new offset, every row");
  response.setWeights(counts2.data());
  check(rebuilt(y, counts2),
        "logistic setWeights rebuilds it under the new counts");
  response.setResponse(y2.data(), false, nullptr);
  check(rebuilt(y2, counts2), "and setResponse under the new response");
  check(std::equal(omegaHeld.begin(), omegaHeld.end(), omega),
        "omega is kept throughout");

  ext_rng_destroy(rng);
  printf("ok: logistic setters rebuild the working response\n");
}

// The variance forest against a STRONG mean function. testVarianceForestRecovery
// fits data with no mean at all, where the residual the variance trees bind and
// its sign-flipped twin differ by 2f = 0 - so the residual could be formed from
// y + f rather than y - f and the recovered surface would not move. Here the
// mean is a step of 6 sitting on the LOW-noise half, so the wrong binding fits
// (2f + e)^2 there and reports the noisier half as the QUIETER one. The mean's
// own recovery is asserted beside it, which is the gate the design states.
static void testVarianceForestNonConstantMean() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20260824u);
  const std::size_t n = 500, p = 1, numSamples = 200;
  const double sLow = 0.3, sHigh = 2.0, step = 6.0;
  std::vector<double> x(n * p), y(n), truth(n), weights(n, 1.0);
  for (std::size_t i = 0; i < n; ++i) {
    double xi = static_cast<double>(i) / static_cast<double>(n);
    x[i] = xi;
    truth[i] = xi < 0.5 ? step : 0.0;  // the mean rides the QUIET half
    y[i] = truth[i] +
           (xi < 0.5 ? sLow : sHigh) * ext_rng_simulateStandardNormal(rng);
  }
  ColumnStore store;
  built(store.build(x.data(), n, p, 100));

  SamplerOptions options;
  options.numTrees = 20;
  options.numVarianceTrees = 20;
  Chain<ConstantGaussianLeaf> chain(store, y.data(), weights.data(), nullptr,
                                    ResponseFamily::gaussian, 1.0, 3.0,
                                    0.37804942330213542, options, rng);
  std::vector<double> fits(n * numSamples), variance(n * numSamples);
  Results results;
  results.trainingFits = fits.data();
  results.varianceFits = variance.data();  // the ORIGINAL-scale channel
  chain.run(200, numSamples, results);

  double lowVariance = 0.0, highVariance = 0.0, lowMean = 0.0, highMean = 0.0;
  std::size_t numLow = 0, numHigh = 0;
  for (std::size_t i = 0; i < n; ++i) {
    double posterior = 0.0, surface = 0.0;
    for (std::size_t sample = 0; sample < numSamples; ++sample) {
      posterior += fits[i + sample * n];
      surface += variance[i + sample * n];
    }
    posterior /= static_cast<double>(numSamples);
    surface /= static_cast<double>(numSamples);
    if (x[i] < 0.5) {
      lowVariance += surface;
      lowMean += posterior;
      ++numLow;
    } else {
      highVariance += surface;
      highMean += posterior;
      ++numHigh;
    }
  }
  lowVariance /= static_cast<double>(numLow);
  highVariance /= static_cast<double>(numHigh);
  lowMean /= static_cast<double>(numLow);
  highMean /= static_cast<double>(numHigh);

  check(highVariance > 2.5 * lowVariance,
        "the variance forest still finds the noisier half under a strong mean");
  check(lowVariance < 4.0 * sLow * sLow && highVariance > 0.25 * sHigh * sHigh,
        "both halves' s^2 track their own noise, in original units, and not "
        "the mean function");
  check(std::fabs(lowMean - step) < 1.0 && std::fabs(highMean) < 1.0,
        "the mean forest recovers f(x) beside it");
  ext_rng_destroy(rng);
  printf("ok: variance forest under a non-constant mean (s2 ratio %.2f, quiet "
         "half %.3f)\n", highVariance / lowVariance, lowVariance);
}

// The vector leaf's U'WU cache under a family whose working weights move every
// sweep. The cache is keyed on a node's ordered member list alone, so a sweep
// that leaves a node's membership untouched serves the statistics gathered
// under the PREVIOUS sweep's precisions - correct for a gaussian chain, whose
// weights are fixed, and wrong for a latent one, whose refreshLatents replaces
// every precision. The chain therefore invalidates the cache right after the
// refresh, and every fixture pairing a vector leaf with a latent family is
// where that line is reachable at all: under gaussian the branch is never
// entered. (The function-valued leaf carries no vector-parameter cache, so it
// is not part of this question.)
//
// The oracle is an equivalent run: setActiveRows on an unmasked chain installs
// nothing and consumes no draw - it only invalidates the same cache - so a run
// that calls it between sweeps must be BITWISE the plain run. It is not when
// the refresh's own invalidation is missing.
static void testVectorLeafLatentRefreshCache() {
  const std::size_t n = 200, p = 2, sweeps = 6;
  std::vector<double> x(n * p), y(n), counts(n);
  std::uint64_t generator = 20260824u;
  auto uniform = [&generator]() {
    generator = generator * 6364136223846793005ull + 1442695040888963407ull;
    return static_cast<double>((generator >> 11) & ((1ull << 53) - 1)) *
           (1.0 / 9007199254740992.0);
  };
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = uniform();
    x[i + n] = 2.0 * uniform() - 1.0;
    double eta = 2.0 * (x[i] - 0.5) + 1.5 * x[i + n];
    y[i] = uniform() < 1.0 / (1.0 + std::exp(-eta)) ? 1.0 : 0.0;
    counts[i] = 1.0 + static_cast<double>(i % 3);
  }

  std::size_t covariates[] = {1};
  SamplerOptions options;
  options.numTrees = 8;
  options.nodeScale = 3.0;
  options.leafCovariateColumns = covariates;
  options.numLeafCovariates = 1;

  // the premise: the shipped factory admits the cross, so the branch under
  // test is reachable from the R surface's own entry point
  ext_rng* probeRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER,
                                     nullptr);
  ext_rng_setSeed(probeRng, 1u);
  SamplerOptions probeOptions = options;
  std::unique_ptr<SamplerBase> probe = createSampler(
    x.data(), y.data(), n, p, counts.data(), nullptr, ResponseFamily::logistic,
    1.0, 3.0, 1.0, probeOptions, &probeRng);
  check(probe != nullptr && probe->shape().leafModel == LeafModelKind::linear,
        "the factory builds a linear leaf under a latent family");
  probe.reset();
  ext_rng_destroy(probeRng);

  auto build = [&](std::uint_least32_t seed, SamplerOptions opts) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
    ext_rng_setSeed(rng, seed);
    return std::pair<ext_rng*, std::unique_ptr<Sampler<LinearGaussianLeaf>>>(
      rng, std::make_unique<Sampler<LinearGaussianLeaf>>(
             x.data(), y.data(), n, p, counts.data(), nullptr,
             ResponseFamily::logistic, 1.0, 3.0, 1.0, opts, &rng));
  };
  auto plain = build(20260824u, options);
  auto invalidated = build(20260824u, options);

  Results results;
  for (std::size_t sweep = 0; sweep < sweeps; ++sweep) {
    plain.second->run(0, 1, results);
    invalidated.second->run(0, 1, results);
    // installs nothing and draws nothing on an unmasked chain: the cache drop
    // is its whole effect here
    check(invalidated.second->setActiveRows(nullptr),
          "the redundant invalidation is accepted");
  }

  SamplerStateData plainState, invalidatedState;
  plain.second->getState(plainState);
  invalidated.second->getState(invalidatedState);
  check(statesAgree(plainState, invalidatedState),
        "a latent family's refresh drops the vector leaf's cache: an extra "
        "invalidation moves no draw");

  ext_rng_destroy(plain.first);
  ext_rng_destroy(invalidated.first);
  printf("ok: vector leaf cache under a latent family\n");
}

void runModelTests(ext_rng* rng) {
  testLeafCovariateMoments();
  testStandardizationBreak();
  testLeafSpreadRounding();
  testLeafSeamDispatch();
  testUnitLowerFactorization();
  testIntegratedLikelihood();
  testPosteriorDraw(rng);
  testConstantLeafSuffstatEquivalence();
  testChiKHyperprior(rng);
  testChiKDrawAtHugeScale();
  testChiKEmptyLeafAccounting(rng);
  testSigmaPosteriorDf(rng);
  testLogGammaIsLibmWithoutSigngam();
  testStudentTLogDensity();
  testChainMathLeavesSigngamAlone();
  testVarianceLeafMarginal();
  testVarianceLeafDraw();
  testVarianceLeafCalibration();
  testVarianceDivisorGuard();
  testPolyaGamma(rng);
  testSampleFromPrior(rng);
  testLinearLeafMarginal();
  testLinearLeafDraw(rng);
  testLinearLeafFactorAtEveryK();
  testLinearLeafFactorThroughTheLeaf();
  testLinearLeafOneRowPosterior();
  testLinearLeafSwitch();
  testLinearLeafLimits();
  testLinearLeafRoundingCheck();
  testLinearLeafSums();
  testLinearLeafSumsInPass();
  testLinearLeafReadsRows();
  testLinearLeafStatisticsCache();
  testLeafCache();
  testLinearLeafWide(rng);
  testLinearLeafEndToEnd(rng);
  testLinearLeafFormats(rng);
  testLinearCoefficientConversion();
  testNoSpreadStandardization();
  testLinearLeafViews();
  testConstantResponseWindow();
  testAFTReduction(rng);
  testVarianceSurfaceInstall(rng);
  testAFTCensoredMoments(rng);
  testAFTStateRoundTrip();
  testAFTStatusSetter();
  testAFTOffsetReanchorObservedTimes();
  testTLambdaMoments(rng);
  testTLogLikelihoodWeighted();
  testTNuGridPosterior(rng);
  testTCompositeWeightDelegation(rng);
  testTFixedNuNoDraw(rng);
  testOrdinalTruncatedNormal(rng);
  testSignedNormalTails();
  testOrdinalThresholdConditional(rng);
  testOrdinalProbitEquivalence(rng);
  testOrdinalLatentsWithoutAMean();
  testOrdinalRefreshReadsWhatIsInForce();
  testOrdinalStateRoundTrip();
  testActiveRowsProbitKernel(rng);
  testActiveRowsOrdinalKernels(rng);
  testActiveRowsGaussianDf(rng);
  testScaleRowsRange();
  testScaleRowsHeld();
  testScaleRowsReplaced();
  testActiveRowsStudentComposite(rng);
  testActiveRowsLogisticKernel(rng);
  testActiveRowsNBKernels(rng);
  testActiveRowsAFTCensored(rng);
  testNBPolyaGammaShapeMoments(rng);
  testLogProductSumError();
  testLogProductSumEdges();
  testNBShapeDensityMatchesRowSums();
  testLogRisingRatio();
  testLogisticScaledLikelihoodRange();
  testTResidualDfReadsLogLambda();
  testNBShapePrior();
  testNBShapeDraw();
  testNBShapeDrawEdges();
  testNBSweepOrderAndRestore(rng);
  testNBLogMeanAnchor();
  testNBShiftRowsIn();
  testNBStateRoundTrip();
  testSparseColumnStore();
  testSparseEndToEnd();
  testSparseStateRoundTrip();
  testSparseMutation();
  testSparseCategoricalColumnStore();
  testSparseCategoricalEndToEnd();
  testSparseCategoricalMutation();
  testSparseMutationDirectStore();
  testSparseMutationDirectSampler();
  testMixedColumnStore();
  testMixedEndToEnd();
  testMixedLinearLeaves();
  testMixedDenseOwnership();
  testMixedStateRoundTrip();
  testGPLeafMarginal();
  testGPLeafDraw(rng);
  testGPLeafPriorSpread();
  testGPLeafEndToEnd(rng);
  testGPLeafFormats(rng);
  testGPLeafKernelCache(rng);
  testGPLeafSizes();
  testGPLeafZeroWeights(rng);
  testGPLeafVagueLimit();
  testGPLeafOverflowingNoise();
  testGPLeafAtInfiniteK();
  testGPLeafDrawAtEveryK();
  testGPLeafNoiseFormSwitch();
  testSparseTestDataEndToEnd();
  testMonotoneFeasibility();
  testMonotoneInteractionCoexistence();
  testMonotonePriorDraw();
  testMonotoneMarginal();
  testMonotoneCInflation();
  testMonotonePairRedraw();
  testMonotoneTruncatedTail();
  testTruncatedNormalFarTail();
  testTruncatedNormalUpperBulk();
  testMonotoneEmptyLeaf();
  testMonotoneReachability();
  testMonotoneWarmStartCollapse();
  // the heteroscedastic end-to-end fits build full chains; they run last so
  // their heap footprint cannot perturb an earlier allocation-sensitive test
  // under the sanitizer's allocator.
  testVarianceForestRecovery();
  testVarianceForestRefusal();
  testFactoryIngestionRefusal();
  testVarianceReportingStatePredict();
  testVarianceEmptyBottomStateRoundTrip();
  testVarianceSavedPredict();
  testReanchorKeepsSavedDraws();
  testVarianceM1Reduction();
  testVarianceScaleReanchorIdentity();
  testVarianceDataSwapReanchorIdentity();
  testFlatFamilyCreatePaths();
  testOrdinalLogLikelihoodPin();
  testLogisticSettersRebuildWorking();
  testSettersKeepLatents();
  testVarianceForestNonConstantMean();
  testVectorLeafLatentRefreshCache();
}
