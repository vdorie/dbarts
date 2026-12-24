#ifndef BARTCORE_MODEL_HPP
#define BARTCORE_MODEL_HPP

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cassert>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <cfloat>
#include <climits>
#include <chrono>
#include <exception>
#include <functional>
#include <limits>
#include <new>
#include <memory>
#include <numbers>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <external/random.h>
#include <external/stats.h> // ext_dnorm, ext_pnorm for the log-likelihood channel
#include <misc/stats.h>
#include <misc/studentT.hpp>
#include <misc/linearAlgebra.h>

#include "compiler.hpp"
#include "data.hpp"
#include "logsum.hpp"
#include "pgrows.hpp"
#include "tree.hpp"

namespace bartcore {

/// Leaf models the conjugate engine can run must be integrable: they expose
/// a closed-form log marginal over their parameters, scored through node
/// context - (tree, working response, weights, node) - which is all the
/// moves ever see. Parameter shape splits the hierarchy below that: scalar
/// models (one parameter per leaf) keep the scalar draw interface,
/// vector models write numParams() doubles per leaf, evaluate fits per
/// observation and mark a draw rounding sets for the chain's sweep check
/// (drewInaccurateLeaf, cleared by clearInaccurateLeaves), function-valued
/// models draw one value per member observation directly into the fit vector
/// (the fits ARE the parameters). Chain code branches on the shape traits at
/// compile time, so a scalar leaf model never instantiates the vector or
/// function paths.
template <typename L>
concept LeafModelCore =
  requires(const L leaf, const Tree& tree, const double* v, double d,
           std::int32_t node) {
    { L::hasVectorParams } -> std::convertible_to<bool>;
    { L::hasFunctionParams } -> std::convertible_to<bool>;
    { leaf.logIntegratedLikelihoodForNode(tree, v, v, d, d, node) }
      -> std::same_as<double>;
  };

template <typename L>
concept ScalarLeafModel = LeafModelCore<L> && !L::hasVectorParams &&
  !L::hasFunctionParams &&
  requires(const L leaf, ext_rng* rng, const Tree& tree, double d,
           std::int32_t node) {
    { leaf.drawFromPosteriorForNode(rng, tree, d, d, node) }
      -> std::same_as<double>;
    { leaf.drawFromPrior(rng, d) } -> std::same_as<double>;
  };

template <typename L>
concept VectorLeafModel = LeafModelCore<L> && L::hasVectorParams &&
  requires(const L leaf, L mutableLeaf, ext_rng* rng, const Tree& tree,
           const double* v, double d, std::int32_t node, double* out,
           std::size_t i) {
    { leaf.numParams() } -> std::same_as<std::size_t>;
    { leaf.drawFromPosteriorForNode(rng, tree, v, v, d, d, node, out) }
      -> std::same_as<void>;
    { leaf.drawFromPrior(rng, d, out) } -> std::same_as<void>;
    { leaf.fitForObservation(v, i) } -> std::same_as<double>;
    { leaf.fitForTestObservation(v, i) } -> std::same_as<double>;
    { leaf.drewInaccurateLeaf() } -> std::same_as<bool>;
    { mutableLeaf.clearInaccurateLeaves() } -> std::same_as<void>;
  };

/// Sufficient statistics from one function-valued leaf draw, feeding the
/// leaf-scale chi-squared update: the standardized sum of squares
/// (f' C^-1 f for a GP draw, the squared value for a constant-fallback draw)
/// in sumSquaredParams, and the draw's parameter count in numParams.
struct FunctionLeafDrawStats {
  double sumSquaredParams = 0.0;
  double numParams = 0.0;
};

/// How much of a Gaussian-process fit was actually a Gaussian process: leaf
/// evaluations reaching a GP entry point, and the ones that found the leaf
/// over the size cap and scored or drew it as a constant leaf instead. A leaf
/// too large for the cubic kernel math is a silent substitution otherwise -
/// the fit is coherent, but it is not the model that was asked for - so the
/// share is carried out to the caller. Zero on every non-GP leaf model.
struct GPFallbackTally {
  std::size_t evaluations = 0;
  std::size_t fallbacks = 0;

  void add(const GPFallbackTally& other) {
    evaluations += other.evaluations;
    fallbacks += other.fallbacks;
  }
};

/// The counts of a run that took longer than the threshold: how many, and
/// the slowest one's seconds, pair-union size and down-sets. A tally that has
/// noted any count holds the sizes of one, whatever the clock read: the first
/// noted keeps its sizes, and only a strictly slower one replaces them.
struct SlowCountTally {
  std::size_t slowCounts = 0;
  double slowestSeconds = 0.0;
  std::size_t slowestLeaves = 0, slowestDownSets = 0;

  void note(double seconds, std::size_t leaves, std::size_t downSets) {
    if (slowCounts++ != 0 && seconds <= slowestSeconds) return;
    slowestSeconds = seconds;
    slowestLeaves = leaves;
    slowestDownSets = downSets;
  }
  /// Sums \p other into this tally: the counts add, and the slowest count's
  /// fields are other's where it is strictly slower or this tally has noted
  /// none.
  void add(const SlowCountTally& other) {
    if (other.slowCounts == 0) return;
    if (slowCounts == 0 || other.slowestSeconds > slowestSeconds) {
      slowestSeconds = other.slowestSeconds;
      slowestLeaves = other.slowestLeaves;
      slowestDownSets = other.slowestDownSets;
    }
    slowCounts += other.slowCounts;
  }
};

/// Function-valued leaves: draws write one value per member observation into
/// the caller's fit vector, so parameters need no per-tree storage. Test
/// rows evaluate through a per-draw cache the chain resets with
/// beginTreeDraw before each tree's parameter sweep.
template <typename L>
concept FunctionLeafModel = LeafModelCore<L> && L::hasFunctionParams &&
  requires(const L leaf, ext_rng* rng, const Tree& tree, const double* v,
           double d, std::int32_t node, double* fits, std::size_t i) {
    { leaf.beginTreeDraw(tree) } -> std::same_as<void>;
    { leaf.drawFromPosteriorForNode(rng, tree, v, v, d, d, node, fits) }
      -> std::same_as<FunctionLeafDrawStats>;
    { leaf.drawFromPriorForNode(rng, tree, d, node, fits) }
      -> std::same_as<FunctionLeafDrawStats>;
    { leaf.fitForTestObservationForNode(tree, node, i) }
      -> std::same_as<double>;
  };

template <typename L>
concept IntegrableLeafModel =
  ScalarLeafModel<L> || VectorLeafModel<L> || FunctionLeafModel<L>;

/// Leaf models that take covariates, standardized by constants the leaf holds
/// and a data replacement may keep, derive again or supply.
template <typename L>
concept CovariateLeafModel = VectorLeafModel<L> || FunctionLeafModel<L>;

/// A conjugate scale leaf: one positive variance factor per leaf, scored and
/// drawn through the weighted sum of squared residuals over the node. It
/// shares the marginal shape of a ScalarLeafModel (LeafModelCore, one
/// parameter) but its draw consumes (y, weights) directly - the conjugate
/// statistic is a scale suffstat the node does not cache - rather than the
/// cached location suffstat (sum w, sum wz) the ScalarLeafModel draw reads.
/// The variance forest (heteroscedastic BART) declares it; no location leaf
/// does, and it is not IntegrableLeafModel, so
/// the scale path never instantiates in an existing sampler.
template <typename L>
concept ScaleLeafModel = LeafModelCore<L> && !L::hasVectorParams &&
  !L::hasFunctionParams &&
  requires(const L leaf, ext_rng* rng, const Tree& tree, const double* v,
           double d, std::int32_t node) {
    { leaf.drawFromPosteriorForNode(rng, tree, v, v, d, d, node) }
      -> std::same_as<double>;
    { leaf.drawFromPrior(rng) } -> std::same_as<double>;
  };

/// Leaf models whose birth/death/change/swap structure moves the conjugate
/// machinery can score: any integrable leaf, plus the scale leaf. The scale
/// leaf falls through the SAME per-leaf marginal sum (logLikelihoodForBranch)
/// with a scale statistic in place of a location one; only the leaf parameter
/// DRAW differs, and that is dispatched outside the move.
template <typename L>
concept MoveScorableLeafModel = IntegrableLeafModel<L> || ScaleLeafModel<L>;

/// Optional leaf-model seams the engine dispatches on at compile time; no
/// default leaf declares either, so both compile out and the rng stream is
/// unchanged. A TreeDrawLeafModel draws its whole leaf vector in one coupled
/// sweep (the monotone constrained draw) in place of the default independent
/// per-node draw. A ParamScoringLeafModel scores a structure move against the
/// current leaf-parameter vector M (the tree's persistent block) rather than
/// integrating every leaf out - the generic hook a constrained-conjugate
/// (monotone) or non-conjugate (heteroscedastic) move specializes.
template <typename L>
concept TreeDrawLeafModel =
  requires(const L leaf, ext_rng* rng, const Tree& tree,
           const std::vector<std::int32_t>& bottoms, double d, double* out) {
    { leaf.drawParametersForTree(rng, tree, bottoms, d, d, out) }
      -> std::same_as<void>;
  };

template <typename L>
concept ParamScoringLeafModel =
  requires(const L leaf, const Tree& tree, std::int32_t branchIndex,
           const double* y, const double* weights, double k, double sigma2,
           const double* leafParams) {
    { leaf.logLikelihoodForBranchWithParams(tree, branchIndex, y, weights, k,
                                            sigma2, leafParams) }
      -> std::same_as<double>;
  };

/// Optional seam for a leaf whose leaves are coupled by an ORDER constraint,
/// so a per-leaf prior sd varies within the tree (the monotone leaf's
/// c-inflation: a leaf with a constrained neighbor draws at
/// cInflation * scale / k and the rest at scale / k). A leaf-level shift
/// reads the per-leaf sds through it, one tree at a time, and a tree
/// carrying an empty leaf is out of its reach: the empty leaf carries a
/// value that bounds its occupied neighbors, so a shift restricted to the
/// occupied ones can leave the cone. priorSdsForTree calls
/// visit(node, sd) for each leaf of \p bottoms in order and allocates
/// nothing once the scratch it reuses has been sized to this tree, by the
/// tree's own leaf draw or by an earlier call on it. No unconstrained leaf
/// declares it, and the seam compiles out to the common scale / k.
template <typename L>
concept ConstrainedLeafModel =
  requires(const L leaf, const Tree& tree,
           const std::vector<std::int32_t>& bottoms, const double* mu,
           double k, void (*visit)(std::int32_t, double)) {
    { leaf.priorSdsForTree(tree, bottoms, mu, k, visit) }
      -> std::same_as<void>;
  };

/// Optional seam for a leaf whose prior over leaf values is normalized per
/// tree (the monotone leaf under its "leaf" prior: iid leaves restricted to
/// the tree's cone and divided by Z_T, the cone's unconstrained mass). A
/// birth/death move adds log(Z_T0 / Z_T*) to a birth's log ratio and
/// subtracts it from a death's, T* the finer tree. The move calls
/// prepareLogNormalizerRatio while T* is in place, which returns the free
/// bound log m >= log(Z_T0 / Z_T*), and logNormalizerRatio only when the
/// bound leaves the decision open; the second reads what the first built,
/// not the tree. normalizerIsActive is false where the prior carries no
/// normalizer, and no unconstrained leaf declares the seam, so it compiles
/// out there. The count has no limit: it polls the cancel function the chain
/// installs, throwing CountCanceled, and times itself into a slow-count
/// tally the chain resets per run.
template <typename L>
concept NormalizedLeafModel =
  requires(const L leaf, L mutableLeaf, const Tree& tree, std::int32_t node,
           const std::function<bool()>* cancel) {
    { leaf.normalizerIsActive() } -> std::same_as<bool>;
    { leaf.prepareLogNormalizerRatio(tree, node) } -> std::same_as<double>;
    { leaf.logNormalizerRatio() } -> std::same_as<double>;
    { mutableLeaf.setCountCancel(cancel) } -> std::same_as<void>;
    { leaf.slowCountTally() } -> std::same_as<SlowCountTally>;
    { mutableLeaf.resetSlowCountTally() } -> std::same_as<void>;
  };

/// Constant Gaussian leaf: mu ~ N(0, (scale / k)^2), Gaussian likelihood.
struct ConstantGaussianLeaf {
  static constexpr bool hasVectorParams = false;
  static constexpr bool hasFunctionParams = false;

  double scale;  // nodeScale / sqrt(numTrees)

  // The (sum w, sum wz) sufficient statistic drives the marginal and the draw
  // directly. The raw response sum of squares a full CGM marginal carries is
  // additive over a node's members, so it cancels in every birth/death MH
  // ratio; dropping it leaves only the mean-explained term below.
  double logIntegratedLikelihood(double k, double residualVariance,
                                 double sumWeights,
                                 double sumWeightedResponse) const {
    // negated so a NaN or a negative total lands here as well; both are
    // unreachable under the bridge's nonnegative-weight validation and a
    // combiner's w m^2, and this guard is all that stands between them and a
    // division by the total below
    if (!(sumWeights > 0.0)) return 0.0;

    double priorPrecision = (k / scale) * (k / scale);
    // an infinite prior precision (k infinite, or large enough that its
    // square overflows) pins the leaf at zero, so the data terms cancel and
    // the marginal takes its limit, 0; the formula below gives Inf / Inf
    if (!(priorPrecision <= DBL_MAX)) return 0.0;
    double posteriorPrecision = sumWeights / residualVariance;
    double mean = sumWeightedResponse / sumWeights;
    double explainedSumOfSquares = sumWeightedResponse * mean;

    double result;
    result  = 0.5 * std::log(priorPrecision / (priorPrecision + posteriorPrecision));
    result += 0.5 * explainedSumOfSquares / residualVariance;
    result -= 0.5 * ((priorPrecision * mean) * (posteriorPrecision * mean)) /
              (priorPrecision + posteriorPrecision);
    return result;
  }

  double drawFromPosterior(ext_rng* rng, double k, double sumWeights,
                           double sumWeightedResponse,
                           double residualVariance) const {
    double priorPrecision = (k / scale) * (k / scale);
    double posteriorPrecision = sumWeights / residualVariance;
    double posteriorMean = (sumWeightedResponse / residualVariance) /
                           (priorPrecision + posteriorPrecision);
    double posteriorSd = 1.0 / std::sqrt(priorPrecision + posteriorPrecision);
    return posteriorMean + posteriorSd * ext_rng_simulateStandardNormal(rng);
  }

  double drawFromPrior(ext_rng* rng, double k) const {
    return (scale / k) * ext_rng_simulateStandardNormal(rng);
  }

  // The node-context interface the engine drives; delegates to the scalar
  // math above against the node's cached sufficient statistic. y and weights
  // are unused now that the node caches both sums; the residual pointer is
  // templated so the fp32-residual path (const float*) resolves here without a
  // conversion.
  template <typename ResidT>
  double logIntegratedLikelihoodForNode(const Tree& tree, const ResidT*,
                                        const double*, double k,
                                        double residualVariance,
                                        int32_t nodeIndex) const {
    const Node& node(tree.at(nodeIndex));
    return logIntegratedLikelihood(k, residualVariance, node.sumWeights,
                                   node.sumWeightedResponse);
  }

  double drawFromPosteriorForNode(ext_rng* rng, const Tree& tree, double k,
                                  double residualVariance,
                                  int32_t nodeIndex) const {
    const Node& node(tree.at(nodeIndex));
    return drawFromPosterior(rng, k, node.sumWeights,
                             node.sumWeightedResponse, residualVariance);
  }
};

static_assert(ScalarLeafModel<ConstantGaussianLeaf>);

/// Constant variance (scale) leaf for the heteroscedastic variance forest
/// (HBART; Pratola, Chipman, George, McCulloch 2020). Each leaf carries one
/// positive variance
/// factor s^2_k ~ chi^-2(nu', lambda'^2) - the scaled-inverse-chi-squared prior
/// dbarts's sigma prior uses (ChiSquaredScalePrior), here calibrated per
/// variance tree. The conjugate statistic is (n_k, sum_k w_i r_i^2) over the
/// node's index span, where r_i is the caller-supplied scaled residual
/// e_i / sqrt(s^2_{-j}(x_i)) and w_i the case weight; the leaf accumulates its
/// own per call (the LinearGaussianLeaf precedent), so no shared node stat
/// widens and the mean path stays byte-identical. `scale` is on the VARIANCE
/// scale (= ChiSquaredScalePrior::scale = Pratola et al. (2020)'s lambda'^2),
/// so at m' = 1
/// the calibration collapses to the homoscedastic (nu, scale) exactly.
struct ConstantVarianceLeaf {
  static constexpr bool hasVectorParams = false;
  static constexpr bool hasFunctionParams = false;

  double degreesOfFreedom = 3.0;  // nu'
  double scale = 1.0;             // lambda'^2, variance scale
  // whether the weights the leaf reads are frequencies, each row standing for
  // w observations in its count, or precisions, each positive row one; the
  // owner sets it at every calibration, which builds the leaf afresh
  bool weightsCount = false;

  /// Per-tree calibration from the homoscedastic sigma prior
  /// (nu, scale) over m' variance trees, mean-matching the leaf product's
  /// prior to chi^-2(nu, scale): lambda'^2 = scale^(1/m') and
  /// nu' = 2 / [1 - (1 - 2/nu)^(1/m')]. At m' = 1 this returns (nu, scale).
  static ConstantVarianceLeaf calibrated(double df, double scale,
                                         std::size_t numTrees) {
    double m = static_cast<double>(numTrees);
    double leafScale = std::pow(scale, 1.0 / m);
    double leafDf = 2.0 / (1.0 - std::pow(1.0 - 2.0 / df, 1.0 / m));
    return ConstantVarianceLeaf{leafDf, leafScale, false};
  }

  /// log integral of prod N(r_i; 0, s^2 / w_i) against the chi^-2(nu, scale)
  /// prior (paper eq. 7), dropping the (2 pi)^{-n/2} (prod w_i)^{1/2} factor
  /// additive over the node's members - conserved under any repartition, the
  /// same reason the constant leaf drops its raw sum of squares. With n
  /// positive-weight rows and ssr = sum w_i r_i^2:
  ///   (nu/2) log(nu scale / 2) - lgamma(nu/2)
  ///     + lgamma((n+nu)/2) - ((n+nu)/2) log((ssr + nu scale)/2).
  /// A leaf no positive-weight row reaches (n = 0) returns exactly 0: the
  /// four terms cancel there in exact arithmetic and not in floating point.
  double logIntegratedLikelihood(double n, double ssr) const {
    if (n == 0.0) return 0.0;
    double priorScale = degreesOfFreedom * scale;
    return 0.5 * degreesOfFreedom * std::log(0.5 * priorScale) -
           misc_logGamma(0.5 * degreesOfFreedom) +
           misc_logGamma(0.5 * (n + degreesOfFreedom)) -
           0.5 * (n + degreesOfFreedom) * std::log(0.5 * (ssr + priorScale));
  }

  double logIntegratedLikelihoodForNode(const Tree& tree, const double* y,
                                        const double* weights, double, double,
                                        int32_t nodeIndex) const {
    double n, ssr;
    accumulate(tree, y, weights, weightsCount, nodeIndex, n, ssr);
    return logIntegratedLikelihood(n, ssr);
  }

  /// s^2_k | r ~ chi^-2(nu + n, [nu scale + ssr] / (nu + n)) (paper eq. 6),
  /// drawn as (nu scale + ssr) / chisq(nu + n) - ChiSquaredScalePrior's update
  /// per leaf. An empty leaf falls through to the prior draw (no data term).
  double drawFromPosteriorForNode(ext_rng* rng, const Tree& tree,
                                  const double* y, const double* weights,
                                  double, double, int32_t nodeIndex) const {
    double n, ssr;
    accumulate(tree, y, weights, weightsCount, nodeIndex, n, ssr);
    double posteriorScale = degreesOfFreedom * scale + ssr;
    return posteriorScale /
           ext_rng_simulateChiSquared(rng, degreesOfFreedom + n);
  }

  double drawFromPrior(ext_rng* rng) const {
    return degreesOfFreedom * scale /
           ext_rng_simulateChiSquared(rng, degreesOfFreedom);
  }

private:
  /// One pass over the node's index segment: the count of observations the
  /// positive-weight rows stand for - one each, or w each where
  /// \p weightsCount - and the weighted sum of squared (already scaled)
  /// residuals. Zero-weight rows drop from both, as they drop from
  /// ChiSquaredScalePrior's posterior df and SSR.
  static void accumulate(const Tree& tree, const double* y,
                         const double* weights, bool weightsCount,
                         int32_t nodeIndex, double& n, double& ssr) {
    const Node& node(tree.at(nodeIndex));
    n = 0.0;
    ssr = 0.0;
    for (std::size_t m = node.begin; m < node.end; ++m) {
      std::size_t i = tree.indices[m];
      double w = weights == nullptr ? 1.0 : weights[i];
      if (w <= 0.0) continue;
      n += weightsCount ? w : 1.0;
      ssr += w * y[i] * y[i];
    }
  }
};

static_assert(ScaleLeafModel<ConstantVarianceLeaf>);
static_assert(!ScalarLeafModel<ConstantVarianceLeaf>);
static_assert(!IntegrableLeafModel<ConstantVarianceLeaf>);

// ---- Monotone (mBART) constrained constant leaf ---------------------------
//
// A constant leaf whose forest is monotone in a declared subset of predictors
// (Chipman, George, McCulloch, Shively 2022). Each
// tree is constrained so neighboring leaves along a constrained axis are
// ordered; the leaf-parameter draw is a coupled truncated-normal Gibbs sweep
// and the birth/death score is the constrained (truncated) conditional
// marginal (scored under the truncation, not the naive unconstrained marginal
// nor a full integrate-out of the neighbors). It DECLARES the two optional
// leaf seams
// (TreeDrawLeafModel, ParamScoringLeafModel) that the constant leaf does not,
// so it is a separate construction-time instantiation; the unconstrained path
// is byte-identical (design section 8).

inline double gaussianPdf(double z) {
  return std::exp(-0.5 * z * z) / std::sqrt(2.0 * std::numbers::pi);
}
inline double gaussianCdf(double z) {
  return ext_pnorm(z, 0.0, 1.0, 1, 0);
}

/// Adaptive Simpson quadrature of a smooth integrand over [a, b] to the
/// absolute tolerance `tol`; the callers scale the integrand to 1 at its peak
/// and confine [a, b] to a few peak widths, keeping the recursion shallow.
template <typename F>
double monotoneAdaptiveSimpson(F f, double a, double m, double b, double fa,
                               double fm, double fb, double whole, double tol,
                               int depth) {
  double lm = 0.5 * (a + m), rm = 0.5 * (m + b);
  double flm = f(lm), frm = f(rm);
  double left = (m - a) / 6.0 * (fa + 4.0 * flm + fm);
  double right = (b - m) / 6.0 * (fm + 4.0 * frm + fb);
  double both = left + right;
  if (depth <= 0 || std::abs(both - whole) <= 15.0 * tol)
    return both + (both - whole) / 15.0;
  return monotoneAdaptiveSimpson(f, a, lm, m, fa, flm, fm, left, 0.5 * tol,
                                 depth - 1) +
         monotoneAdaptiveSimpson(f, m, rm, b, fm, frm, fb, right, 0.5 * tol,
                                 depth - 1);
}

/// Adaptive Simpson over [a, b] from a single initial panel, for integrands
/// the caller has already confined to a few peak widths; 0 on an empty
/// interval.
template <typename F>
double monotoneSimpson(F f, double a, double b, double tol) {
  if (!(b > a)) return 0.0;
  double m = 0.5 * (a + b);
  double fa = f(a), fm = f(m), fb = f(b);
  double whole = (b - a) / 6.0 * (fa + 4.0 * fm + fb);
  return monotoneAdaptiveSimpson(f, a, m, b, fa, fm, fb, whole, tol, 30);
}

/// log(Phi(hi) - Phi(lo)) for standardized bounds; -HUGE_VAL on an empty
/// interval. A difference of upper tails when the interval sits above zero and
/// of lower tails otherwise, each taken in logs, so a mass deep in either tail
/// neither cancels nor underflows. An interval too narrow for that difference
/// to be resolved - narrower than 1e-5 / (1 + |bound|), or with a difference
/// d of log tails T so small that |d|^3 < 24 ulp(T), where the rounding of
/// the difference outweighs the midpoint rule's error - takes the density at
/// its midpoint times its width instead (error under 1e-12 of the result):
/// pnorm is not monotone to the ulp, so the difference could otherwise come
/// out zero or positive and the log -Inf or NaN. Infinite
/// bounds are resolved here: the log pnorm the engine links returns 0, not
/// -Inf, at an infinite argument.
inline double logStandardNormalMass(double lo, double hi) {
  if (!(hi > lo)) return -HUGE_VAL;
  double width = hi - lo;
  auto midpoint = [&]() {
    double c = 0.5 * (lo + hi);
    return std::log(width) - 0.5 * c * c -
           0.5 * std::log(2.0 * std::numbers::pi) +
           std::log1p((c * c - 1.0) * width * width / 24.0);
  };
  if (width * (1.0 + std::max(std::fabs(lo), std::fabs(hi))) < 1e-5)
    return midpoint();
  bool upperTail = lo > 0.0;
  double nearTail, farTail;
  if (upperTail) {
    nearTail = ext_pnorm(lo, 0.0, 1.0, 0, 1);
    farTail = std::isinf(hi) ? -HUGE_VAL : ext_pnorm(hi, 0.0, 1.0, 0, 1);
  } else {
    nearTail = std::isinf(hi) ? 0.0 : ext_pnorm(hi, 0.0, 1.0, 1, 1);
    farTail = std::isinf(lo) ? -HUGE_VAL : ext_pnorm(lo, 0.0, 1.0, 1, 1);
  }
  double d = farTail - nearTail;  // < 0 when resolved
  if (std::isfinite(farTail) &&
      !(-d * d * d > 24.0 * DBL_EPSILON * std::max(std::fabs(nearTail),
                                                  std::fabs(farTail))))
    return midpoint();
  return nearTail + (d > -std::numbers::ln2 ? std::log(-std::expm1(d))
                                            : std::log1p(-std::exp(d)));
}

/// Where a log-concave density on [lo, hi] lives, relative to its peak: the
/// mode, the log density there, and the support cut on each side at the first
/// doubling step where the log density is 50 below the peak (log-concavity
/// keeps everything past the cut lower still, decaying at least as fast, so
/// the mass cut is of order e^-50 of the mass kept). A log-concave density
/// that falls 1 within w of its mode falls 50 within 50 w, so a fixed number
/// of panels a side spans it at a few peak widths each. Taking everything
/// relative to the peak means a density deep in a tail neither underflows nor
/// cancels. peak is -Inf when the density is -Inf everywhere searched.
struct LogConcaveSupport {
  double mode, peak, lower, upper;
};

/// Locate the support of `logDensity` on [lo, hi]: a bracket and a
/// golden-section search for the mode to `modeTolerance` times `scale`, then
/// the cuts. `start` lies in [lo, hi] at or left of the mode (the density is
/// nondecreasing on [lo, start]) and `scale` is a positive length the
/// searches start from.
template <typename F>
LogConcaveSupport monotoneLogConcaveSupport(F logDensity, double lo, double hi,
                                            double start, double scale,
                                            double modeTolerance) {
  constexpr double maxDrop = 50.0;
  constexpr int maxDoublings = 2100;  // past the double range from any start
  const double h0 = 1e-3 * scale;

  // bracket the mode: walk right from start, doubling, until the density
  // falls; the mode then lies in [left, right]
  double left = start, best = start, fBest = logDensity(start), right = hi;
  {
    double h = h0;
    for (int it = 0; it < maxDoublings; ++it, h *= 2.0) {
      double t = start + h;
      if (!(t < hi)) break;
      double ft = logDensity(t);
      if (ft < fBest) {
        right = t;
        break;
      }
      left = best;
      best = t;
      fBest = ft;
    }
    if (!std::isfinite(right)) right = start + h;
  }

  // golden-section search inside the bracket; the peak only anchors the scale
  // and the cuts, so a location good to a small fraction of its width is
  // enough
  const double g = 0.3819660112501051;  // 2 - golden ratio
  double a = left, b = right;
  double c = a + g * (b - a), d = b - g * (b - a);
  double fc = logDensity(c), fd = logDensity(d);
  for (int it = 0; it < 200; ++it) {
    if (!(b - a > 1e-14 * (std::fabs(a) + std::fabs(b)) +
                    modeTolerance * scale))
      break;
    if (fc >= fd) {
      b = d;
      d = c;
      fd = fc;
      c = a + g * (b - a);
      fc = logDensity(c);
    } else {
      a = c;
      c = d;
      fc = fd;
      d = b - g * (b - a);
      fd = logDensity(d);
    }
  }
  LogConcaveSupport support{best, fBest, best, best};
  if (fc > support.peak) {
    support.mode = c;
    support.peak = fc;
  }
  if (fd > support.peak) {
    support.mode = d;
    support.peak = fd;
  }
  const double mode = support.mode, peak = support.peak;
  support.lower = support.upper = mode;
  if (!std::isfinite(peak)) return support;

  // the cut on one side: the first doubling step past which the log density
  // is maxDrop below the peak, or the interval's end
  const double hStart = std::max(1e-7 * scale, 4.0 * (b - a));
  auto cutAt = [&](double sign, double end) {
    double h = hStart;
    for (int it = 0; it < maxDoublings; ++it, h *= 2.0) {
      double t = mode + sign * h;
      if (sign < 0.0 ? !(t > end) : !(t < end)) return end;
      if (peak - logDensity(t) >= maxDrop) return t;
    }
    return mode + sign * h;
  };
  if (mode > lo) support.lower = cutAt(-1.0, lo);
  if (mode < hi) support.upper = cutAt(1.0, hi);
  return support;
}

/// Adaptive Gauss-Kronrod (7-point Gauss, 15-point Kronrod) quadrature over
/// [a, b], bisecting while the two rules differ by more than `tol`; the
/// Kronrod value is returned, whose error on a smooth panel is far below that
/// difference.
template <typename F>
double monotoneGaussKronrod(F f, double a, double b, double tol, int depth) {
  static constexpr double xgk[8] = {
    0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
    0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
    0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
    0.207784955007898467600689403773245, 0.0};
  static constexpr double wgk[8] = {
    0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
    0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
    0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
    0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
  static constexpr double wg[4] = {
    0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
    0.381830050505118944950369775488975, 0.417959183673469387755102040816327};
  double center = 0.5 * (a + b), half = 0.5 * (b - a);
  double fc = f(center);
  double kronrod = wgk[7] * fc, gauss = wg[3] * fc;
  for (int j = 0; j < 7; ++j) {
    double pair = f(center - half * xgk[j]) + f(center + half * xgk[j]);
    kronrod += wgk[j] * pair;
    if (j % 2 == 1) gauss += wg[j / 2] * pair;
  }
  kronrod *= half;
  gauss *= half;
  if (depth <= 0 || std::fabs(kronrod - gauss) <= tol) return kronrod;
  return monotoneGaussKronrod(f, a, center, 0.5 * tol, depth - 1) +
         monotoneGaussKronrod(f, center, b, 0.5 * tol, depth - 1);
}

/// log of the integral over [lo, hi] of a log-concave density given as its
/// log, with `start` and `scale` as for monotoneLogConcaveSupport: the peak
/// plus the log of the peak-relative integral, so a density whose every
/// value underflows still has a finite log integral. Gauss-Kronrod over
/// panels whose edges run out from the mode geometrically, the first an
/// eighth of `scale` (or of the side, when shorter) wide, so a feature on
/// the scale of the density's narrowest width next to the mode is resolved
/// however wide the support; a panel holding `kink` (a point where the
/// density is not smooth; NaN for none) is split there. Each panel's
/// tolerance is 1e-12 times its width; the integral of a log-concave density
/// at most 1 whose support is cut 50 nats down is at least about 1/100 of
/// that support's width, so the relative error is below 1e-10. -HUGE_VAL when
/// the density is -Inf everywhere searched.
template <typename F>
double monotoneLogIntegrateLogConcave(F logDensity, double lo, double hi,
                                      double start, double scale,
                                      double kink) {
  LogConcaveSupport support =
    monotoneLogConcaveSupport(logDensity, lo, hi, start, scale, 1e-3);
  if (!std::isfinite(support.peak)) return -HUGE_VAL;
  if (!(support.upper > support.lower)) return -HUGE_VAL;
  const double peak = support.peak, mode = support.mode;
  auto density = [&](double x) { return std::exp(logDensity(x) - peak); };
  auto panel = [&](double a, double b) {
    if (!(b > a)) return 0.0;
    if (kink > a && kink < b)
      return monotoneGaussKronrod(density, a, kink, 1e-12 * (kink - a), 12) +
             monotoneGaussKronrod(density, kink, b, 1e-12 * (b - kink), 12);
    return monotoneGaussKronrod(density, a, b, 1e-12 * (b - a), 12);
  };
  double total = 0.0;
  for (double sign : {-1.0, 1.0}) {
    double end = sign < 0.0 ? support.lower : support.upper;
    double length = std::fabs(end - mode);
    if (!(length > 0.0)) continue;
    double width = 0.125 * std::min(scale, length), reached = 0.0;
    while (reached < length) {
      double next = std::min(length, reached + width);
      if (next >= 0.75 * length) next = length;  // no sliver past the last
      double a = mode + sign * reached, b = mode + sign * next;
      total += sign < 0.0 ? panel(b, a) : panel(a, b);
      reached = next;
      width *= 2.0;
    }
  }
  return peak + std::log(total);
}

/// Inverse CDF at u in [0, 1) of a log-concave density on [lo, hi], given as
/// its log up to a constant, with `start` and `scale` as for
/// monotoneLogConcaveSupport: a composite adaptive Simpson cumulative over
/// 16 panels a side of the cut support, then safeguarded Newton inside the
/// panel holding the target, bisecting whenever a step leaves the panel's
/// bracket.
template <typename F>
double monotoneInvertLogConcave(F logDensity, double lo, double hi,
                                double start, double scale, double u) {
  constexpr int panelsPerSide = 16;
  LogConcaveSupport support =
    monotoneLogConcaveSupport(logDensity, lo, hi, start, scale, 1e-9);
  const double mode = support.mode, peak = support.peak;
  const double lower = support.lower, upper = support.upper;
  if (!std::isfinite(peak)) return std::clamp(mode, lo, hi);
  if (!(upper > lower)) return std::clamp(mode, lo, hi);

  auto density = [&](double x) { return std::exp(logDensity(x) - peak); };
  std::array<double, 2 * panelsPerSide + 1> edges, cumulative;
  int numEdges = 0;
  for (int k = 0; k < panelsPerSide && mode > lower; ++k)
    edges[numEdges++] = lower + (mode - lower) * k / panelsPerSide;
  edges[numEdges++] = mode;
  for (int k = 1; k <= panelsPerSide && upper > mode; ++k)
    edges[numEdges++] = k == panelsPerSide
      ? upper : mode + (upper - mode) * k / panelsPerSide;
  cumulative[0] = 0.0;
  for (int k = 1; k < numEdges; ++k)
    cumulative[k] = cumulative[k - 1] +
      monotoneSimpson(density, edges[k - 1], edges[k],
                      1e-10 * (edges[k] - edges[k - 1]));
  double total = cumulative[numEdges - 1];
  if (!(total > 0.0)) return std::clamp(mode, lo, hi);

  double target = u * total;
  int j = 0;
  while (j < numEdges - 2 && !(cumulative[j + 1] > target)) ++j;
  double xa = edges[j], xb = edges[j + 1];
  double width = xb - xa, mass = cumulative[j + 1] - cumulative[j];
  double remainder = target - cumulative[j];
  double x = mass > 0.0 ? xa + width * std::min(1.0, remainder / mass)
                        : xa + 0.5 * width;
  // the cumulative is carried from the last evaluated point, so each step
  // integrates only the distance it moved
  double xRef = edges[j], cumulativeRef = 0.0;
  for (int it = 0; it < 100; ++it) {
    double step = x >= xRef
      ? monotoneSimpson(density, xRef, x, 1e-11 * width)
      : -monotoneSimpson(density, x, xRef, 1e-11 * width);
    xRef = x;
    cumulativeRef += step;
    double excess = cumulativeRef - remainder;
    if (excess == 0.0) break;
    if (excess > 0.0) xb = x;
    else              xa = x;
    double fx = density(x);
    double next = x - excess / fx;
    if (!(fx > 0.0) || !(next > xa && next < xb)) next = 0.5 * (xa + xb);
    bool converged = std::fabs(next - x) <= 1e-12 * width;
    x = next;
    if (converged || !(xb - xa > 1e-12 * width)) break;
  }
  return std::clamp(x, lo, hi);
}

/// Where prediction can route a point to each of a tree's leaves, per split
/// variable. A point holds one value per predictor: a code on a threshold
/// axis, a level on a subset axis, or missing on either. Each rule tests one
/// predictor, so a leaf's points are a product over the split variables of
/// the values its ancestors send its way:
/// - threshold axis: codes [lo, hi] and whether a missing value reaches it;
/// - subset axis: the reachable levels, the missing position included.
/// A missing value is a value of an axis only when its training column has
/// one (predict refuses one otherwise): where no rule was drawn for it, its
/// route is a labeling artifact, and reading it would make the order depend
/// on which side of a level split is called left. Two leaves are related
/// along a constrained threshold
/// axis when their intervals touch there and some value reaches both on every
/// other axis: exactly when a point of one and a point of the other differ
/// only in that predictor, by one code. A missing value in the constrained
/// predictor has no position along it and takes no part in its adjacency.
struct MonotoneLeafGeometry {
  std::vector<std::int32_t> leaves;
  std::vector<std::int32_t> axes;          // distinct split variables
  std::vector<std::uint8_t> bySubset;      // per axis
  std::vector<std::size_t> firstWord, numWords;  // subset axes, in a leaf's row
  std::size_t levelWords = 0;
  std::vector<std::int32_t> lo, hi;        // leaves x axes
  std::vector<std::uint8_t> reachesMissing;  // leaves x axes
  std::vector<std::uint64_t> levels;       // leaves x levelWords
  std::vector<std::int32_t> axisOf;        // by variable, -1 off the tree

  /// Fill from the tree over `leaves` (bottom nodes, any order).
  void build(const Tree& tree, const ColumnStore& data,
             const std::vector<std::int32_t>& leaves_) {
    leaves = leaves_;
    axes.clear();
    bySubset.clear();
    firstWord.clear();
    numWords.clear();
    if (axisOf.size() != data.numPredictors)
      axisOf.assign(data.numPredictors, -1);
    // axisOf is all -1 between builds, whichever way one leaves: an
    // allocation failure part way otherwise strands an axis index the next
    // build reads past its axes
    struct AxisReset {
      MonotoneLeafGeometry& geometry;
      ~AxisReset() {
        for (std::int32_t v : geometry.axes)
          geometry.axisOf[static_cast<std::size_t>(v)] = -1;
      }
    } axisReset{*this};
    levelWords = 0;
    collectAxes(tree, 0, data);
    std::size_t numAxes = axes.size(), numLeaves = leaves.size();
    lo.resize(numLeaves * numAxes);
    hi.resize(numLeaves * numAxes);
    reachesMissing.resize(numLeaves * numAxes);
    levels.assign(numLeaves * levelWords, 0);
    for (std::size_t l = 0; l < numLeaves; ++l) {
      std::int32_t* leafLo = lo.data() + l * numAxes;
      std::int32_t* leafHi = hi.data() + l * numAxes;
      std::uint8_t* leafMissing = reachesMissing.data() + l * numAxes;
      std::uint64_t* leafLevels = levels.data() + l * levelWords;
      for (std::size_t a = 0; a < numAxes; ++a) {
        std::size_t v = static_cast<std::size_t>(axes[a]);
        leafMissing[a] = data.hasMissing[v];
        if (!bySubset[a]) {
          leafLo[a] = 0;
          leafHi[a] = static_cast<std::int32_t>(data.numCuts[v]);
          continue;
        }
        std::uint32_t numCategories = data.categoryCounts[v];
        std::uint64_t* words = leafLevels + firstWord[a];
        for (std::uint32_t c = 0; c < numCategories; ++c) maskSetBit(words, c);
        if (data.hasMissing[v])
          maskSetBit(words, static_cast<std::uint32_t>(
                              missingCategoryCode(numCategories)));
      }
      std::int32_t current = leaves[l];
      while (tree.at(current).parent != invalidNode) {
        bool isRight = current == tree.at(tree.at(current).parent).leftChild + 1;
        current = tree.at(current).parent;
        const Rule& rule = tree.at(current).rule;
        std::size_t a =
          static_cast<std::size_t>(axisOf[static_cast<std::size_t>(rule.variableIndex)]);
        if (bySubset[a]) {
          const std::uint64_t* directions =
            numWords[a] > 1 ? tree.maskWordsFor(rule) : &rule.bits;
          std::uint64_t* words = leafLevels + firstWord[a];
          for (std::size_t w = 0; w < numWords[a]; ++w)
            words[w] &= isRight ? directions[w] : ~directions[w];
          continue;
        }
        if (isRight) leafLo[a] = std::max(leafLo[a], rule.splitIndex() + 1);
        else         leafHi[a] = std::min(leafHi[a], rule.splitIndex());
        if (tree.ruleMissingGoesRight(data, rule) != isRight) leafMissing[a] = 0;
      }
    }
  }

  /// Whether some value of axis a reaches both leaves (row indices).
  bool share(std::size_t l, std::size_t r, std::size_t a) const {
    std::size_t numAxes = axes.size();
    if (bySubset[a]) {
      const std::uint64_t* wl = levels.data() + l * levelWords + firstWord[a];
      const std::uint64_t* wr = levels.data() + r * levelWords + firstWord[a];
      for (std::size_t w = 0; w < numWords[a]; ++w)
        if ((wl[w] & wr[w]) != 0) return true;
      return false;
    }
    std::size_t il = l * numAxes + a, ir = r * numAxes + a;
    return std::max(lo[il], lo[ir]) <= std::min(hi[il], hi[ir]) ||
           (reachesMissing[il] != 0 && reachesMissing[ir] != 0);
  }

  /// +1 when leaf row l is directly below row r in the order, -1 when r is
  /// below l, 0 when unrelated. A pair relates along one axis at most: the
  /// two sides of a split share no value on its axis.
  int relation(std::size_t l, std::size_t r,
               const std::int8_t* directions) const {
    std::size_t numAxes = axes.size();
    for (std::size_t a = 0; a < numAxes; ++a) {
      std::int8_t direction = directions[axes[a]];
      if (direction == 0 || bySubset[a]) continue;
      std::size_t il = l * numAxes + a, ir = r * numAxes + a;
      bool rightAbove = hi[il] + 1 == lo[ir];
      if (!rightAbove && hi[ir] + 1 != lo[il]) continue;
      bool shared = true;
      for (std::size_t b = 0; b < numAxes && shared; ++b)
        shared = b == a || share(l, r, b);
      if (!shared) continue;
      return rightAbove == (direction > 0) ? 1 : -1;
    }
    return 0;
  }

private:
  void collectAxes(const Tree& tree, std::int32_t node,
                   const ColumnStore& data) {
    if (tree.at(node).isBottom()) return;
    std::int32_t v = tree.at(node).rule.variableIndex;
    std::size_t j = static_cast<std::size_t>(v);
    if (axisOf[j] < 0) {
      // the axis first, so the reset finds every index set
      axes.push_back(v);
      axisOf[j] = static_cast<std::int32_t>(axes.size() - 1);
      bool subset = data.splitsBySubset(j);
      bySubset.push_back(subset ? 1 : 0);
      std::size_t words = subset ? maskWordsForCount(data.categoryCounts[j]) : 0;
      firstWord.push_back(levelWords);
      numWords.push_back(words);
      levelWords += words;
    }
    collectAxes(tree, tree.at(node).leftChild, data);
    collectAxes(tree, tree.at(node).leftChild + 1, data);
  }
};

/// Scratch for the neighbor walk (per-leaf, reused across the sweep).
struct MonotoneNeighborScratch {
  std::vector<std::int32_t> branch, allBottoms, leaves;
  MonotoneLeafGeometry geometry;
};

/// Bounds [a, b] on the value of the leaf in geometry row rowK from its
/// neighbors' frozen mu over rows [0, numRows), plus whether it has any
/// neighbor along a constrained axis (c-inflation). A neighbor below it in
/// the order (MonotoneLeafGeometry::relation) lower-bounds its value, one
/// above upper-bounds it. A neighbor whose node is in `skip` still marks it
/// constrained but contributes no bound - the touched leaves of a move,
/// integrated out rather than frozen.
inline void monotoneBoundsFromGeometry(const MonotoneLeafGeometry& geometry,
                                       const std::int8_t* directions,
                                       std::size_t numRows, std::size_t rowK,
                                       const double* mu,
                                       const std::int32_t* skip,
                                       std::size_t numSkip, double* aOut,
                                       double* bOut, bool* constrained) {
  double a = -HUGE_VAL, b = HUGE_VAL;
  bool hasConstrainedNeighbor = false;
  std::int32_t k = geometry.leaves[rowK];
  for (std::size_t row = 0; row < numRows; ++row) {
    std::int32_t j = geometry.leaves[row];
    if (j == k) continue;
    int relation = geometry.relation(row, rowK, directions);
    if (relation == 0) continue;
    hasConstrainedNeighbor = true;
    bool jSkipped = false;
    for (std::size_t t = 0; t < numSkip; ++t)
      if (skip[t] == j) jSkipped = true;
    if (jSkipped) continue;
    if (relation > 0) a = std::max(a, mu[j]);
    else              b = std::min(b, mu[j]);
  }
  *aOut = a;
  *bOut = b;
  *constrained = hasConstrainedNeighbor;
}

/// monotoneBoundsFromGeometry for leaf k among `bottoms`, building the
/// geometry in scratch.
inline void monotoneNeighborBounds(const Tree& tree, const ColumnStore& data,
                                   const std::int8_t* directions,
                                   const std::vector<std::int32_t>& bottoms,
                                   std::int32_t k, const double* mu,
                                   const std::int32_t* skip, std::size_t numSkip,
                                   MonotoneNeighborScratch& scratch, double* aOut,
                                   double* bOut, bool* constrained) {
  scratch.leaves = bottoms;
  std::size_t rowK = static_cast<std::size_t>(
    std::find(scratch.leaves.begin(), scratch.leaves.end(), k) -
    scratch.leaves.begin());
  if (rowK == scratch.leaves.size()) scratch.leaves.push_back(k);
  scratch.geometry.build(tree, data, scratch.leaves);
  monotoneBoundsFromGeometry(scratch.geometry, directions, bottoms.size(), rowK,
                             mu, skip, numSkip, aOut, bOut, constrained);
}

/// True when every leaf's value lies within its neighbor bounds - the monotone
/// feasibility invariant. Empty leaves are held to it too: they carry drawn
/// values, and the cone and its normalizer range over every leaf. It reads
/// the rules and the leaf values only, never the partition. Each related
/// pair is tested as both of its leaves' bounds would test it.
/// tol is a test slack for rounding at a bound; it changes no draw. It
/// allocates nothing where \p s has once held the geometry of a tree of this
/// structure on this store (reserveMonotoneFeasibility).
inline bool monotoneTreeIsFeasible(const Tree& tree, const ColumnStore& data,
                                   const std::int8_t* directions,
                                   const double* mu,
                                   MonotoneNeighborScratch& s,
                                   double tol = 1e-9) {
  s.allBottoms.clear();
  tree.fillBottom(0, s.allBottoms);
  MonotoneLeafGeometry& geometry = s.geometry;
  geometry.build(tree, data, s.allBottoms);
  std::size_t numLeaves = s.allBottoms.size();
  for (std::size_t l = 0; l < numLeaves; ++l) {
    for (std::size_t r = l + 1; r < numLeaves; ++r) {
      int relation = geometry.relation(l, r, directions);
      if (relation == 0) continue;
      double lower = mu[s.allBottoms[relation > 0 ? l : r]];
      double upper = mu[s.allBottoms[relation > 0 ? r : l]];
      if (upper < lower - tol || lower > upper + tol) return false;
    }
  }
  return true;
}

/// The same with scratch of its own.
inline bool monotoneTreeIsFeasible(const Tree& tree, const ColumnStore& data,
                                   const std::int8_t* directions,
                                   const double* mu, double tol = 1e-9) {
  MonotoneNeighborScratch s;
  return monotoneTreeIsFeasible(tree, data, directions, mu, s, tol);
}

/// Gives \p s the room a later monotoneTreeIsFeasible of \p tree needs. The
/// room follows from the tree's nodes and columns and the store's level
/// counts alone: a rule's direction or cut, or a column's has-missing flag,
/// that moves in between does not change it.
inline void reserveMonotoneFeasibility(const Tree& tree,
                                       const ColumnStore& data,
                                       MonotoneNeighborScratch& s) {
  s.allBottoms.clear();
  tree.fillBottom(0, s.allBottoms);
  s.geometry.build(tree, data, s.allBottoms);
}

/// collapseMonotoneTree at and below \p node; whether it merged anything.
inline bool collapseMonotoneBelow(Tree& tree, std::int32_t node,
                                  const ColumnStore& data,
                                  const std::int8_t* directions,
                                  const double* weights,
                                  std::vector<double>& mu,
                                  MonotoneNeighborScratch& s, double tol) {
  if (tree.at(node).isBottom()) return false;
  std::int32_t left = tree.at(node).leftChild, right = left + 1;
  bool merged = collapseMonotoneBelow(tree, left, data, directions, weights,
                                      mu, s, tol);
  merged = collapseMonotoneBelow(tree, right, data, directions, weights, mu,
                                 s, tol) || merged;
  std::size_t v = static_cast<std::size_t>(tree.at(node).rule.variableIndex);
  if (directions[v] == 0 || data.splitsBySubset(v)) return merged;

  // whether every related pair across the split is in order, each side as
  // its leaves or as one leaf at its merged value
  std::vector<std::int32_t> leftLeaves, rightLeaves;
  tree.fillBottom(left, leftLeaves);
  tree.fillBottom(right, rightLeaves);
  double leftMerged = 0.0, rightMerged = 0.0;
  std::vector<double> values;
  auto holds = [&](bool mergeLeft, bool mergeRight) {
    s.leaves = mergeLeft ? std::vector<std::int32_t>{left} : leftLeaves;
    std::size_t numLeft = s.leaves.size();
    values.clear();
    for (std::int32_t i : s.leaves)
      values.push_back(mergeLeft ? leftMerged : mu[i]);
    if (mergeRight)
      s.leaves.push_back(right);
    else
      s.leaves.insert(s.leaves.end(), rightLeaves.begin(), rightLeaves.end());
    for (std::size_t r = numLeft; r < s.leaves.size(); ++r)
      values.push_back(mergeRight ? rightMerged : mu[s.leaves[r]]);
    s.geometry.build(tree, data, s.leaves);
    for (std::size_t l = 0; l < numLeft; ++l) {
      for (std::size_t r = numLeft; r < s.leaves.size(); ++r) {
        int relation = s.geometry.relation(l, r, directions);
        if (relation == 0) continue;
        double lower = values[relation > 0 ? l : r];
        double upper = values[relation > 0 ? r : l];
        if (upper < lower - tol || lower > upper + tol) return false;
      }
    }
    return true;
  };
  if (holds(false, false)) return merged;
  tree.subtreeMergedParameter(left, weights, mu, 1, &leftMerged);
  tree.subtreeMergedParameter(right, weights, mu, 1, &rightMerged);

  // one side, the one of fewer nodes first and the left on a tie; then the
  // other; then both, the split kept; then the split itself. A side that is
  // one leaf already is no candidate.
  bool leftIsLeaf = leftLeaves.size() == 1;
  bool rightIsLeaf = rightLeaves.size() == 1;
  bool rightFirst = rightLeaves.size() < leftLeaves.size();
  for (bool mergeRight : {rightFirst, !rightFirst}) {
    if (mergeRight ? rightIsLeaf : leftIsLeaf) continue;
    if (holds(!mergeRight, mergeRight)) {
      tree.mergeSubtreeToLeaf(mergeRight ? right : left, weights, mu);
      return true;
    }
  }
  if (!leftIsLeaf && !rightIsLeaf && holds(true, true)) {
    tree.mergeSubtreeToLeaf(left, weights, mu);
    tree.mergeSubtreeToLeaf(right, weights, mu);
    return true;
  }
  tree.mergeSubtreeToLeaf(node, weights, mu);
  return true;
}

/// Puts a tree's leaf values into the monotone order by merging where it
/// breaks. Two leaves relate only across the lowest split that separates
/// them, and only where it is on a constrained column, so the walk goes from
/// the leaves up, a split after both its sides, and at such a split with a
/// pair across it out of order takes the first of: one side merged, the side
/// of fewer nodes first and the left on a tie; the other side; both, the
/// split kept; the split itself. A candidate is judged without changing the
/// tree, by monotoneTreeIsFeasible's relation and tolerance. Each merge is one
/// leaf at the mean of the leaves it replaces weighted by the rows each holds
/// under \p weights (null for unit weights), so the tree's mean over its rows
/// is kept; the rows must be routed. A tree in order is left as it is.
/// \p mu is indexed by arena id. Returns whether anything was merged.
inline bool collapseMonotoneTree(Tree& tree, const ColumnStore& data,
                                 const std::int8_t* directions,
                                 const double* weights, std::vector<double>& mu,
                                 double tol = 1e-9) {
  MonotoneNeighborScratch s;
  return collapseMonotoneBelow(tree, 0, data, directions, weights, mu, s, tol);
}

// ---- Monotone leaf order: linear-extension counts --------------------------
//
// Related leaves share one prior sd, so the chance that a tree's iid leaves
// land in its cone is Z_T = prod over the components C of its leaf order of
// e(C) / |C|!, e the number of linear extensions. e is counted by a layered
// DP over down-sets (#P-complete in general; no count limit). Every term is
// positive, so nothing cancels; counts are held as a double times a power of
// two per layer, exact to 2^53 and never overflowing. Only the monotone leaf
// calls any of this.

/// One component of a tree's leaf order over local labels 0..size-1: each
/// element's direct predecessors as a words-long bitset. The closure is not
/// needed: the DP adds an element once its direct predecessors are in, which
/// by induction yields exactly the down-sets of the closure.
struct MonotoneOrderComponent {
  std::size_t size = 0, words = 0;
  std::vector<std::uint64_t> predecessors;  // size x words
  // per element, the range of words its predecessors occupy
  std::vector<std::uint32_t> firstWord, endWord;
  std::vector<std::int32_t> leaves;  // node id by local label

  const std::uint64_t* predecessorsOf(std::size_t x) const {
    return predecessors.data() + x * words;
  }
  void reset(std::size_t size_) {
    size = size_;
    words = (size + 63) / 64;
    predecessors.assign(size * words, 0);
    leaves.clear();
  }
  void addPredecessor(std::size_t x, std::size_t y) {
    predecessors[x * words + y / 64] |= std::uint64_t(1) << (y % 64);
  }
  /// Fill firstWord and endWord once predecessors are complete.
  void finish() {
    firstWord.assign(size, 0);
    endWord.assign(size, 0);
    for (std::size_t x = 0; x < size; ++x) {
      const std::uint64_t* p = predecessorsOf(x);
      std::size_t first = words, end = 0;
      for (std::size_t w = 0; w < words; ++w) {
        if (p[w] == 0) continue;
        first = std::min(first, w);
        end = w + 1;
      }
      firstWord[x] = static_cast<std::uint32_t>(first < end ? first : 0);
      endWord[x] = static_cast<std::uint32_t>(end);
    }
  }
};

/// A tree's leaf order: its bottoms in fillBottom order, each one's component
/// and local label there, and the components, isolated leaves included.
struct MonotoneLeafOrder {
  std::vector<std::int32_t> leaves;
  std::vector<std::size_t> componentOf, labelOf;
  std::vector<MonotoneOrderComponent> components;
  MonotoneLeafGeometry geometry;  // the builder's scratch

  std::size_t positionOf(std::int32_t node) const {
    return static_cast<std::size_t>(
      std::find(leaves.begin(), leaves.end(), node) - leaves.begin());
  }
};

/// Build a tree's leaf order from MonotoneLeafGeometry::relation, the test
/// monotoneNeighborBounds applies.
inline void buildMonotoneLeafOrder(const Tree& tree, const ColumnStore& data,
                                   const std::int8_t* directions,
                                   MonotoneLeafOrder& order) {
  MonotoneLeafGeometry& geometry = order.geometry;
  std::vector<std::int32_t>& leaves = order.leaves;
  leaves.clear();
  tree.fillBottom(0, leaves);
  std::size_t numLeaves = leaves.size();
  geometry.build(tree, data, leaves);

  std::vector<std::size_t> root(numLeaves);
  for (std::size_t l = 0; l < numLeaves; ++l) root[l] = l;
  auto findRoot = [&root](std::size_t x) {
    while (root[x] != x) x = root[x] = root[root[x]];
    return x;
  };
  std::vector<std::pair<std::size_t, std::size_t>> edges;  // (lower, upper)
  for (std::size_t l = 0; l < numLeaves; ++l) {
    for (std::size_t r = l + 1; r < numLeaves; ++r) {
      int relation = geometry.relation(l, r, directions);
      if (relation == 0) continue;
      edges.emplace_back(relation > 0 ? l : r, relation > 0 ? r : l);
      root[findRoot(l)] = findRoot(r);
    }
  }

  order.componentOf.assign(numLeaves, 0);
  order.labelOf.assign(numLeaves, 0);
  order.components.clear();
  std::vector<std::size_t> componentOfRoot(numLeaves, numLeaves), sizes;
  for (std::size_t l = 0; l < numLeaves; ++l) {
    std::size_t r = findRoot(l);
    if (componentOfRoot[r] == numLeaves) {
      componentOfRoot[r] = sizes.size();
      sizes.push_back(0);
    }
    order.componentOf[l] = componentOfRoot[r];
    order.labelOf[l] = sizes[componentOfRoot[r]]++;
  }
  order.components.resize(sizes.size());
  for (std::size_t c = 0; c < sizes.size(); ++c)
    order.components[c].reset(sizes[c]);
  for (std::size_t l = 0; l < numLeaves; ++l)
    order.components[order.componentOf[l]].leaves.push_back(leaves[l]);
  for (const auto& edge : edges)
    order.components[order.componentOf[edge.second]].addPredecessor(
      order.labelOf[edge.second], order.labelOf[edge.first]);
  for (MonotoneOrderComponent& component : order.components) component.finish();
}

/// T0's order from T*'s component holding a move's pair: c2 merged into c1
/// with the union of their relations (a merged leaf's relations are its
/// children's), c2's label removed and the labels above it shifted down.
inline void monotoneMergePair(const MonotoneOrderComponent& c, std::size_t c1,
                              std::size_t c2, MonotoneOrderComponent& out) {
  out.reset(c.size - 1);
  auto relabel = [c1, c2](std::size_t y) {
    if (y == c2) y = c1;
    return y > c2 ? y - 1 : y;
  };
  for (std::size_t x = 0; x < c.size; ++x) {
    std::size_t target = relabel(x);
    const std::uint64_t* p = c.predecessorsOf(x);
    for (std::size_t w = 0; w < c.words; ++w)
      for (std::uint64_t bits = p[w]; bits != 0; bits &= bits - 1) {
        std::size_t y = relabel(w * 64 + std::countr_zero(bits));
        if (y != target) out.addPredecessor(target, y);
      }
  }
  out.finish();
}

/// Every down-set of one size, keyed by its bitset: the forward count f(D),
/// the orderings of D, and the backward count g(D), the linear extensions of
/// the rest, each a double times 2^exponent. table is open addressing with
/// linear probing over index + 1 (0 empty), so a layer holds fewer than
/// 2^32 - 1 down-sets.
struct MonotoneDownSetLayer {
  std::vector<std::uint64_t> keys;
  std::vector<double> forward, backward;
  std::vector<std::uint32_t> table;
  std::int64_t forwardExponent = 0, backwardExponent = 0;

  std::size_t size() const { return forward.size(); }
};

inline std::uint64_t monotoneDownSetHash(const std::uint64_t* key,
                                         std::size_t words) {
  std::uint64_t h = 0x9E3779B97F4A7C15ull;
  for (std::size_t w = 0; w < words; ++w) {
    h ^= key[w];
    h = (h ^ (h >> 30)) * 0xBF58476D1CE4E5B9ull;
    h = (h ^ (h >> 27)) * 0x94D049BB133111EBull;
    h ^= h >> 31;
  }
  return h;
}

inline void monotoneLayerClear(MonotoneDownSetLayer& layer,
                               std::size_t capacity) {
  layer.keys.clear();
  layer.forward.clear();
  layer.backward.clear();
  layer.table.assign(capacity, 0);
  layer.forwardExponent = layer.backwardExponent = 0;
}

/// The index of a down-set the layer holds; it must hold it.
inline std::size_t monotoneLayerFind(const MonotoneDownSetLayer& layer,
                                     const std::uint64_t* key,
                                     std::size_t words) {
  std::size_t mask = layer.table.size() - 1;
  std::size_t slot = monotoneDownSetHash(key, words) & mask;
  for (;; slot = (slot + 1) & mask) {
    std::size_t index = layer.table[slot] - 1;
    if (std::equal(key, key + words, layer.keys.data() + index * words))
      return index;
  }
}

inline std::size_t monotoneLayerInsert(MonotoneDownSetLayer& layer,
                                       const std::uint64_t* key,
                                       std::size_t words) {
  std::size_t count = layer.forward.size();
  if (2 * (count + 1) > layer.table.size()) {
    layer.table.assign(2 * layer.table.size(), 0);
    std::size_t mask = layer.table.size() - 1;
    for (std::size_t i = 0; i < count; ++i) {
      std::size_t slot =
        monotoneDownSetHash(layer.keys.data() + i * words, words) & mask;
      while (layer.table[slot] != 0) slot = (slot + 1) & mask;
      layer.table[slot] = static_cast<std::uint32_t>(i + 1);
    }
  }
  std::size_t mask = layer.table.size() - 1;
  for (std::size_t slot = monotoneDownSetHash(key, words) & mask;;
       slot = (slot + 1) & mask) {
    std::uint32_t entry = layer.table[slot];
    if (entry == 0) {
      layer.table[slot] = static_cast<std::uint32_t>(count + 1);
      layer.keys.insert(layer.keys.end(), key, key + words);
      layer.forward.push_back(0.0);
      return count;
    }
    if (std::equal(key, key + words, layer.keys.data() + (entry - 1) * words))
      return entry - 1;
  }
}

/// Scale values by a power of two so the largest lies in [1/2, 1), returning
/// the exponent taken out. Exact: only exponents change.
inline std::int64_t monotoneRescale(std::vector<double>& values) {
  double largest = 0.0;
  for (double v : values) largest = std::max(largest, v);
  if (!(largest > 0.0)) return 0;
  int exponent;
  std::frexp(largest, &exponent);
  double factor = std::ldexp(1.0, -exponent);
  for (double& v : values) v *= factor;
  return exponent;
}

/// Call f(x) for every element x outside down-set D whose predecessors all
/// lie in D, so D + x is a down-set.
template <typename F>
inline void monotoneForEachAddable(const MonotoneOrderComponent& c,
                                   const std::uint64_t* downSet, F f) {
  std::size_t last = c.size % 64;
  for (std::size_t w = 0; w < c.words; ++w) {
    std::uint64_t open = ~downSet[w];
    if (w + 1 == c.words && last != 0) open &= (std::uint64_t(1) << last) - 1;
    for (; open != 0; open &= open - 1) {
      std::size_t x = w * 64 + std::countr_zero(open);
      const std::uint64_t* p = c.predecessorsOf(x);
      bool ready = true;
      for (std::size_t u = c.firstWord[x]; u < c.endWord[x] && ready; ++u)
        ready = (p[u] & ~downSet[u]) == 0;
      if (ready) f(x);
    }
  }
}

/// Bytes a layer holds: its keys, counts and hash table.
inline std::size_t monotoneLayerBytes(const MonotoneDownSetLayer& layer) {
  return layer.keys.size() * sizeof(std::uint64_t) +
         (layer.forward.size() + layer.backward.size()) * sizeof(double) +
         layer.table.size() * sizeof(std::uint32_t);
}

/// Thrown from inside an order count whose cancel function turned true. The
/// count has no limit, so this is how a run stops in the middle of one.
struct CountCanceled : std::exception {
  const char* what() const noexcept override {
    return "the monotone leaf order count was interrupted";
  }
};

/// An allocation failure while a monotone tree's leaf order is built and
/// counted for one tree, still a bad_alloc to every handler, carrying a
/// sentence a host can show as is. The site says which caller counted: a
/// structure move under the "leaf" prior, or the exact prior draw of the leaf
/// values, which counts under either prior, so that only a smaller tree, not
/// the other prior, avoids it.
struct CountOutOfMemory : std::bad_alloc {
  enum class Site { move, priorDraw };

  explicit CountOutOfMemory(Site site) noexcept : site(site) {}

  const char* what() const noexcept override {
    return site == Site::move
             ? "out of memory counting a monotone tree's leaf order under "
               "prior = \"leaf\"; use more trees or prior = \"joint\""
             : "out of memory counting a monotone tree's leaf order to draw "
               "its leaf values from the prior: the tree has too many leaves "
               "ordered by the constraint; a tree prior that grows smaller "
               "trees (a lower base or a higher power) avoids this, as do "
               "more trees in a fit";
  }

  Site site;
};

/// Process-wide test knobs for the order count, set only between runs: the
/// slow-count threshold in seconds, how many down-sets pass between polls of
/// the cancel function, and a one-shot allocation failure the next count
/// throws on entry.
struct MonotoneCountHooks {
  std::atomic<double> slowSeconds{1.0};
  std::atomic<std::size_t> pollInterval{std::size_t(1) << 16};
  std::atomic<bool> failNextCount{false};
};
inline MonotoneCountHooks& monotoneCountHooks() {
  static MonotoneCountHooks hooks;
  return hooks;
}

/// Scratch for the counter, reused across calls so layers keep capacity.
/// The tallies describe the most recent count: its down-sets, and the most
/// bytes its layers held at once. cancel, when set, is polled every
/// pollInterval down-sets and must be callable from the thread counting.
struct MonotoneCountScratch {
  std::vector<MonotoneDownSetLayer> layers;
  std::vector<std::uint64_t> key, successors;
  MonotoneLeafOrder order;
  MonotoneOrderComponent merged;
  std::vector<double> firstDist, secondDist, weights, values;
  std::vector<std::size_t> candidates, extension;
  std::size_t downSets = 0, peakBytes = 0;
  const std::function<bool()>* cancel = nullptr;
  std::size_t untilPoll = 1;
};

/// One down-set's worth of the cancel poll.
inline void monotonePoll(MonotoneCountScratch& s) {
  if (s.cancel == nullptr || --s.untilPoll != 0) return;
  s.untilPoll = std::max<std::size_t>(
    1, monotoneCountHooks().pollInterval.load(std::memory_order_relaxed));
  if ((*s.cancel)()) throw CountCanceled();
}

/// log e(C) by the layered down-set DP, O(down-sets x size) at one word. With
/// keepAll every layer stays in place (layer k at layers[k]), as the
/// extension draw and the position distributions need; otherwise two
/// alternate. Past `budget` down-sets the count stops and returns NaN,
/// s.downSets then exceeding the budget.
inline double monotoneLogExtensions(
  const MonotoneOrderComponent& c, MonotoneCountScratch& s, bool keepAll,
  std::size_t budget = std::numeric_limits<std::size_t>::max()) {
  MonotoneCountHooks& hooks = monotoneCountHooks();
  if (hooks.failNextCount.load(std::memory_order_relaxed) &&
      hooks.failNextCount.exchange(false))
    throw std::bad_alloc();
  std::size_t n = c.size, words = c.words;
  std::size_t numLayers = keepAll ? n + 1 : 2;
  if (s.layers.size() < numLayers) s.layers.resize(numLayers);
  s.key.assign(words, 0);
  monotoneLayerClear(s.layers[0], 16);
  monotoneLayerInsert(s.layers[0], s.key.data(), words);
  s.layers[0].forward[0] = 1.0;
  s.downSets = 1;
  s.peakBytes = 0;
  std::size_t heldBytes = monotoneLayerBytes(s.layers[0]);
  for (std::size_t k = 0; k < n; ++k) {
    MonotoneDownSetLayer& current = s.layers[keepAll ? k : k % 2];
    MonotoneDownSetLayer& next = s.layers[keepAll ? k + 1 : (k + 1) % 2];
    monotoneLayerClear(
      next, std::bit_ceil(std::max<std::size_t>(16, 2 * current.size())));
    for (std::size_t d = 0; d < current.size(); ++d) {
      monotonePoll(s);
      const std::uint64_t* downSet = current.keys.data() + d * words;
      double count = current.forward[d];
      monotoneForEachAddable(c, downSet, [&](std::size_t x) {
        std::copy(downSet, downSet + words, s.key.begin());
        s.key[x / 64] |= std::uint64_t(1) << (x % 64);
        next.forward[monotoneLayerInsert(next, s.key.data(), words)] += count;
      });
    }
    next.forwardExponent =
      current.forwardExponent + monotoneRescale(next.forward);
    s.downSets += next.size();
    std::size_t nextBytes = monotoneLayerBytes(next);
    s.peakBytes = std::max(s.peakBytes, heldBytes + nextBytes);
    heldBytes = keepAll ? heldBytes + nextBytes : nextBytes;
    if (s.downSets > budget) return std::numeric_limits<double>::quiet_NaN();
  }
  const MonotoneDownSetLayer& whole = s.layers[keepAll ? n : n % 2];
  return std::log(whole.forward[0]) +
         static_cast<double>(whole.forwardExponent) * std::numbers::ln2;
}

/// Backward counts g(D) over the layers a keepAll count left in place.
inline void monotoneBackwardCounts(const MonotoneOrderComponent& c,
                                   MonotoneCountScratch& s) {
  std::size_t n = c.size, words = c.words;
  s.layers[n].backward.assign(1, 1.0);
  s.layers[n].backwardExponent = 0;
  s.key.assign(words, 0);
  for (std::size_t k = n; k-- > 0;) {
    MonotoneDownSetLayer& current = s.layers[k];
    const MonotoneDownSetLayer& up = s.layers[k + 1];
    current.backward.assign(current.size(), 0.0);
    for (std::size_t d = 0; d < current.size(); ++d) {
      monotonePoll(s);
      const std::uint64_t* downSet = current.keys.data() + d * words;
      double sum = 0.0;
      monotoneForEachAddable(c, downSet, [&](std::size_t x) {
        std::copy(downSet, downSet + words, s.key.begin());
        s.key[x / 64] |= std::uint64_t(1) << (x % 64);
        sum += up.backward[monotoneLayerFind(up, s.key.data(), words)];
      });
      current.backward[d] = sum;
    }
    current.backwardExponent =
      up.backwardExponent + monotoneRescale(current.backward);
  }
}

/// log P(x is the (k+1)-th element of a uniform linear extension) at
/// logDist[k], -HUGE_VAL where impossible: the sum over down-sets D of size k
/// that x extends of f(D) g(D + x) / e. Needs a keepAll count and the
/// backward counts. A term's two scaled factors can underflow as a product
/// where the term still matters, so terms are summed relative to the largest
/// one's binary exponent.
inline void monotoneLogPositionDistribution(
  const MonotoneOrderComponent& c, MonotoneCountScratch& s, std::size_t x,
  double logExtensions, std::vector<double>& logDist) {
  std::size_t n = c.size, words = c.words;
  logDist.assign(n, -HUGE_VAL);
  s.key.assign(words, 0);
  std::size_t xWord = x / 64;
  std::uint64_t xBit = std::uint64_t(1) << (x % 64);
  const std::uint64_t* p = c.predecessorsOf(x);
  for (std::size_t k = 0; k < n; ++k) {
    const MonotoneDownSetLayer& current = s.layers[k];
    const MonotoneDownSetLayer& up = s.layers[k + 1];
    double sum = 0.0;
    int top = std::numeric_limits<int>::min();
    for (std::size_t d = 0; d < current.size(); ++d) {
      monotonePoll(s);
      const std::uint64_t* downSet = current.keys.data() + d * words;
      if (downSet[xWord] & xBit) continue;
      bool ready = true;
      for (std::size_t u = c.firstWord[x]; u < c.endWord[x] && ready; ++u)
        ready = (p[u] & ~downSet[u]) == 0;
      if (!ready) continue;
      std::copy(downSet, downSet + words, s.key.begin());
      s.key[xWord] |= xBit;
      int ef, eg;
      double mf = std::frexp(current.forward[d], &ef);
      double g = up.backward[monotoneLayerFind(up, s.key.data(), words)];
      double mg = std::frexp(g, &eg);
      if (mf == 0.0 || mg == 0.0) continue;
      if (ef + eg > top) {
        sum = top == std::numeric_limits<int>::min()
          ? 0.0
          : std::ldexp(sum, top - ef - eg);
        top = ef + eg;
      }
      sum += std::ldexp(mf * mg, ef + eg - top);
    }
    if (sum > 0.0)
      logDist[k] = std::log(sum) +
                   static_cast<double>(top + current.forwardExponent +
                                       up.backwardExponent) * std::numbers::ln2 -
                   logExtensions;
  }
}

/// log theta for a pair in two components of sizes a and b, from c1's and
/// c2's log position distributions: the share of interleavings of the two that
/// put c1 immediately before c2, sum over i and j of P1(i) P2(j)
/// C(i+j-2, i-1) C(a+b-i-j, a-i) / C(a+b, a), binomials held as logs.
inline double monotoneLogAdjacentShare(const std::vector<double>& firstDist,
                                       const std::vector<double>& secondDist,
                                       std::vector<double>& logFactorial) {
  std::size_t a = firstDist.size(), b = secondDist.size();
  logFactorial.resize(a + b + 1);
  for (std::size_t i = 0; i <= a + b; ++i)
    logFactorial[i] = misc_logGamma(static_cast<double>(i) + 1.0);
  auto logChoose = [&logFactorial](std::size_t n, std::size_t k) {
    return logFactorial[n] - logFactorial[k] - logFactorial[n - k];
  };
  auto term = [&](std::size_t i, std::size_t j) {
    return firstDist[i - 1] + secondDist[j - 1] + logChoose(i + j - 2, i - 1) +
           logChoose(a + b - i - j, a - i);
  };
  double largest = -HUGE_VAL;
  for (std::size_t i = 1; i <= a; ++i)
    for (std::size_t j = 1; j <= b; ++j)
      if (firstDist[i - 1] > -HUGE_VAL && secondDist[j - 1] > -HUGE_VAL)
        largest = std::max(largest, term(i, j));
  double sum = 0.0;
  for (std::size_t i = 1; i <= a; ++i)
    for (std::size_t j = 1; j <= b; ++j)
      if (firstDist[i - 1] > -HUGE_VAL && secondDist[j - 1] > -HUGE_VAL)
        sum += std::exp(term(i, j) - largest);
  return largest + std::log(sum) - logChoose(a + b, a);
}

/// log Z_T for a tree: the sum over its components of
/// log e(C) - log |C|!, isolated leaves contributing 0.
inline double monotoneLogNormalizer(const Tree& tree, const ColumnStore& data,
                                    const std::int8_t* directions,
                                    MonotoneCountScratch& s) {
  buildMonotoneLeafOrder(tree, data, directions, s.order);
  double total = 0.0;
  for (const MonotoneOrderComponent& c : s.order.components)
    if (c.size > 1)
      total += monotoneLogExtensions(c, s, false) -
               misc_logGamma(static_cast<double>(c.size) + 1.0);
  return total;
}

/// A birth/death move's pair in T*'s order: the positions of c1, the child
/// lower in the ORDER (the higher-code child on a decreasing axis), and c2.
struct MonotoneMovePair {
  std::size_t first = 0, second = 0;
};

/// The pair `parent`'s two leaf children form in `order`, built from T*.
inline MonotoneMovePair monotoneMovePair(const Tree& tree,
                                         const std::int8_t* directions,
                                         std::int32_t parent,
                                         const MonotoneLeafOrder& order) {
  std::int32_t left = tree.at(parent).leftChild;
  bool flip = directions[tree.at(parent).rule.variableIndex] < 0;
  return {order.positionOf(flip ? left + 1 : left),
          order.positionOf(flip ? left : left + 1)};
}

/// m, the size of the union of T*'s components holding the pair: the bound
/// Z_T0 / Z_T* = m theta <= m, known without counting.
inline std::size_t monotonePairUnionSize(const MonotoneLeafOrder& order,
                                         MonotoneMovePair pair) {
  std::size_t first = order.componentOf[pair.first];
  std::size_t second = order.componentOf[pair.second];
  return order.components[first].size +
         (first == second ? 0 : order.components[second].size);
}

/// Counting work of the most recent monotoneLogPairRatio: the sum over U's
/// components C of D(C) |C|, D the number of down-sets.
struct MonotonePairWork {
  double work = 0.0;
  std::size_t downSets = 0, peakBytes = 0;
};

/// log(Z_T0 / Z_T*) = log(m theta) over s.order, which holds T*'s order.
/// With the pair in one component C*, theta = e(C0) / e(C*), C0 the pair
/// merged, which is symmetric in the pair; in two (only a free split
/// separates them), theta comes from c1's and c2's position distributions and
/// the merged component is not counted. Two isolated leaves give exactly 0.
inline double monotoneLogPairRatio(MonotoneCountScratch& s,
                                   MonotoneMovePair pair,
                                   MonotonePairWork* work = nullptr) {
  const MonotoneLeafOrder& order = s.order;
  const MonotoneOrderComponent& first =
    order.components[order.componentOf[pair.first]];
  const MonotoneOrderComponent& second =
    order.components[order.componentOf[pair.second]];
  MonotonePairWork tally;
  auto note = [&](const MonotoneOrderComponent& c, bool counted) {
    if (counted) tally.work += static_cast<double>(s.downSets) *
                               static_cast<double>(c.size);
    tally.downSets += s.downSets;
    tally.peakBytes = std::max(tally.peakBytes, s.peakBytes);
  };
  double result;
  if (&first == &second) {
    double logStar = monotoneLogExtensions(first, s, false);
    note(first, true);
    monotoneMergePair(first, order.labelOf[pair.first],
                      order.labelOf[pair.second], s.merged);
    result = std::log(static_cast<double>(first.size)) +
             monotoneLogExtensions(s.merged, s, false) - logStar;
    note(s.merged, false);
  } else if (first.size == 1 && second.size == 1) {
    result = 0.0;
    tally.work = 2.0;
  } else {
    double logFirst = monotoneLogExtensions(first, s, true);
    note(first, true);
    monotoneBackwardCounts(first, s);
    monotoneLogPositionDistribution(first, s, order.labelOf[pair.first],
                                    logFirst, s.firstDist);
    double logSecond = monotoneLogExtensions(second, s, true);
    note(second, true);
    monotoneBackwardCounts(second, s);
    monotoneLogPositionDistribution(second, s, order.labelOf[pair.second],
                                    logSecond, s.secondDist);
    result = std::log(static_cast<double>(first.size + second.size)) +
             monotoneLogAdjacentShare(s.firstDist, s.secondDist, s.values);
  }
  if (work != nullptr) *work = tally;
  return result;
}

/// log(Z_T0 / Z_T*) = log(m theta) for a birth/death move, counted on the
/// side of the finer tree T* (the tree as given, `parent`'s children both
/// leaves; T0 has them merged); see monotoneLogPairRatio. Counts both sides;
/// nothing is cached.
inline double monotoneLogNormalizerRatio(const Tree& tree,
                                         const ColumnStore& data,
                                         const std::int8_t* directions,
                                         std::int32_t parent,
                                         MonotoneCountScratch& s) {
  buildMonotoneLeafOrder(tree, data, directions, s.order);
  return monotoneLogPairRatio(
    s, monotoneMovePair(tree, directions, parent, s.order));
}

/// Draw a uniform linear extension of c into out (local labels, lowest
/// first) by backward sampling on the layers a keepAll count left in place:
/// from the whole set, remove a maximal element x with probability
/// f(D - x) / f(D). Every f(D - x) of one D shares a layer's scale.
inline void monotoneDrawExtension(ext_rng* rng, const MonotoneOrderComponent& c,
                                  MonotoneCountScratch& s, std::size_t* out) {
  std::size_t n = c.size, words = c.words;
  s.successors.assign(n * words, 0);
  for (std::size_t x = 0; x < n; ++x) {
    const std::uint64_t* p = c.predecessorsOf(x);
    for (std::size_t w = 0; w < words; ++w)
      for (std::uint64_t bits = p[w]; bits != 0; bits &= bits - 1)
        s.successors[(w * 64 + std::countr_zero(bits)) * words + x / 64] |=
          std::uint64_t(1) << (x % 64);
  }
  std::vector<std::uint64_t> downSet(words, ~std::uint64_t(0));
  if (n % 64 != 0) downSet[words - 1] = (std::uint64_t(1) << (n % 64)) - 1;
  s.key.assign(words, 0);
  for (std::size_t k = n; k > 0; --k) {
    const MonotoneDownSetLayer& below = s.layers[k - 1];
    s.candidates.clear();
    s.weights.clear();
    double total = 0.0;
    for (std::size_t w = 0; w < words; ++w)
      for (std::uint64_t bits = downSet[w]; bits != 0; bits &= bits - 1) {
        std::size_t x = w * 64 + std::countr_zero(bits);
        const std::uint64_t* after = s.successors.data() + x * words;
        bool maximal = true;
        for (std::size_t u = 0; u < words && maximal; ++u)
          maximal = (after[u] & downSet[u]) == 0;
        if (!maximal) continue;
        std::copy(downSet.begin(), downSet.end(), s.key.begin());
        s.key[w] &= ~(std::uint64_t(1) << (x % 64));
        double weight =
          below.forward[monotoneLayerFind(below, s.key.data(), words)];
        s.candidates.push_back(x);
        s.weights.push_back(weight);
        total += weight;
      }
    double target = ext_rng_simulateContinuousUniform(rng) * total;
    std::size_t pick = 0;
    while (pick + 1 < s.candidates.size() && target >= s.weights[pick])
      target -= s.weights[pick++];
    std::size_t x = s.candidates[pick];
    downSet[x / 64] &= ~(std::uint64_t(1) << (x % 64));
    out[k - 1] = x;
  }
}

/// Exact draw of a tree's leaf values from the constrained prior: per
/// component, a uniform linear extension and |C| iid N(0, constrainedSd)
/// draws sorted into it; an isolated leaf draws N(0, freeSd) alone. Every
/// count runs before any leaf is written, so a failure inside one leaves mu
/// as it was.
inline void monotoneDrawPriorLeaves(ext_rng* rng, const Tree& tree,
                                    const ColumnStore& data,
                                    const std::int8_t* directions,
                                    double constrainedSd, double freeSd,
                                    MonotoneCountScratch& s, double* mu) {
  MonotoneLeafOrder& order = s.order;
  buildMonotoneLeafOrder(tree, data, directions, order);
  std::vector<double> drawn(order.leaves.size());
  std::size_t next = 0;
  for (const MonotoneOrderComponent& c : order.components) {
    if (c.size == 1) {
      drawn[next++] = freeSd * ext_rng_simulateStandardNormal(rng);
      continue;
    }
    monotoneLogExtensions(c, s, true);
    s.extension.resize(c.size);
    monotoneDrawExtension(rng, c, s, s.extension.data());
    s.values.resize(c.size);
    for (double& v : s.values)
      v = constrainedSd * ext_rng_simulateStandardNormal(rng);
    std::sort(s.values.begin(), s.values.end());
    for (std::size_t r = 0; r < c.size; ++r)
      drawn[next + s.extension[r]] = s.values[r];
    next += c.size;
  }
  // drawn holds each component's values contiguously, by local label
  next = 0;
  for (const MonotoneOrderComponent& c : order.components) {
    for (std::size_t x = 0; x < c.size; ++x) mu[c.leaves[x]] = drawn[next + x];
    next += c.size;
  }
}

/// The monotone prior. leaf: the CGM tree prior and, given T, iid leaves
/// restricted to the cone C(T) and normalized by Z_T. joint: p_CGM(T) times
/// iid leaves times 1{M in C(T)}, unnormalized, so the tree marginal is
/// p_CGM(T) Z_T.
enum class MonotonePrior : std::uint8_t { leaf = 0, joint = 1 };

struct MonotoneConstantGaussianLeaf {
  static constexpr bool hasVectorParams = false;
  static constexpr bool hasFunctionParams = false;

  double scale = 0.0;
  const ColumnStore* data = nullptr;
  // per-column {-1,0,+1}, owned: the direction spec is copied at construction
  // (the bridge's parsed vector does not outlive the create call) and read
  // every sweep by the geometry
  std::vector<std::int8_t> directions;
  // c^2 = pi / (pi - 1): a constrained leaf uses effective k / c so its post-
  // truncation (skew-normal) marginal variance matches the unconstrained
  // sigma_mu^2 (design section 6).
  double cInflation = 1.0;
  MonotonePrior prior = MonotonePrior::leaf;
  mutable MonotoneNeighborScratch scratch;
  // the order counter's layers and T*'s order between a move's two
  // normalizer calls, and the prior draws' order
  mutable MonotoneCountScratch count;
  mutable MonotoneMovePair pendingPair;
  mutable MonotonePairWork pendingWork;
  mutable std::vector<double> jointDraw;
  mutable SlowCountTally slowCounts;

  // ---- NormalizedLeafModel: the Z_T ratio, "leaf" prior only --------------
  bool normalizerIsActive() const { return prior == MonotonePrior::leaf; }
  /// Builds the tree's leaf order and the move pair the count that follows
  /// reads. An allocation failure in the order build reads as the move's
  /// CountOutOfMemory, as one in the count does; the pair allocates nothing.
  double prepareLogNormalizerRatio(const Tree& tree,
                                   std::int32_t parent) const {
    try {
      buildMonotoneLeafOrder(tree, *data, directions.data(), count.order);
      pendingPair =
        monotoneMovePair(tree, directions.data(), parent, count.order);
    } catch (const std::bad_alloc&) {
      throw CountOutOfMemory(CountOutOfMemory::Site::move);
    }
    return std::log(
      static_cast<double>(monotonePairUnionSize(count.order, pendingPair)));
  }
  double logNormalizerRatio() const {
    auto start = std::chrono::steady_clock::now();
    double result;
    try {
      result = monotoneLogPairRatio(count, pendingPair, &pendingWork);
    } catch (const std::bad_alloc&) {
      throw CountOutOfMemory(CountOutOfMemory::Site::move);
    }
    double seconds = std::chrono::duration<double>(
      std::chrono::steady_clock::now() - start).count();
    if (seconds >
        monotoneCountHooks().slowSeconds.load(std::memory_order_relaxed))
      slowCounts.note(seconds, monotonePairUnionSize(count.order, pendingPair),
                      pendingWork.downSets);
    return result;
  }
  void setCountCancel(const std::function<bool()>* cancel) {
    count.cancel = cancel;
    count.untilPoll = std::max<std::size_t>(
      1, monotoneCountHooks().pollInterval.load(std::memory_order_relaxed));
  }
  SlowCountTally slowCountTally() const { return slowCounts; }
  void resetSlowCountTally() { slowCounts = SlowCountTally(); }

  double priorSd(double k, bool constrained) const {
    return (constrained ? cInflation : 1.0) * scale / k;
  }
  /// The ConstrainedLeafModel seam: each leaf's own prior sd, read off the
  /// cone geometry rather than assumed common over the tree. The geometry is
  /// built once for the tree, as drawParametersForTree builds it, so the
  /// scratch it reuses is the one the tree's own leaf draw sized. `mu`
  /// supplies the neighbor values the bound walk reads; only the
  /// constrained/free verdict is used here, and that is a function of the
  /// structure alone.
  template <typename Visit>
  void priorSdsForTree(const Tree& tree,
                       const std::vector<std::int32_t>& bottoms,
                       const double* mu, double k, Visit&& visit) const {
    scratch.geometry.build(tree, *data, bottoms);
    for (std::size_t row = 0; row < bottoms.size(); ++row) {
      double a, b;
      bool constrained;
      monotoneBoundsFromGeometry(scratch.geometry, directions.data(),
                                 bottoms.size(), row, mu, nullptr, 0, &a, &b,
                                 &constrained);
      visit(bottoms[row], priorSd(k, constrained));
    }
  }
  void posterior(double sumWeights, double sumWeightedResponse,
                 double residualVariance, double priorStdDev, double* mean,
                 double* stdDev) const {
    double priorPrecision = 1.0 / (priorStdDev * priorStdDev);
    double posteriorPrecision = sumWeights / residualVariance;
    double variance = 1.0 / (priorPrecision + posteriorPrecision);
    *stdDev = std::sqrt(variance);
    *mean = (sumWeightedResponse / residualVariance) * variance;
  }

  // ---- ScalarLeafModel surface (never on the constrained hot path) ---------
  double logIntegratedLikelihood(double k, double residualVariance,
                                 double sumWeights,
                                 double sumWeightedResponse) const {
    return ConstantGaussianLeaf{scale}.logIntegratedLikelihood(
      k, residualVariance, sumWeights, sumWeightedResponse);
  }
  double logIntegratedLikelihoodForNode(const Tree& tree, const double* y,
                                        const double* w, double k,
                                        double residualVariance,
                                        std::int32_t nodeIndex) const {
    return ConstantGaussianLeaf{scale}.logIntegratedLikelihoodForNode(
      tree, y, w, k, residualVariance, nodeIndex);
  }
  double drawFromPosteriorForNode(ext_rng* rng, const Tree& tree, double k,
                                  double residualVariance,
                                  std::int32_t nodeIndex) const {
    return ConstantGaussianLeaf{scale}.drawFromPosteriorForNode(
      rng, tree, k, residualVariance, nodeIndex);
  }
  double drawFromPrior(ext_rng* rng, double k) const {
    return ConstantGaussianLeaf{scale}.drawFromPrior(rng, k);
  }

  // Draw from N(m, s^2) truncated to (a, b], using the sd-1 primitives; an
  // unbounded side passes through. NaN when the primitive's tail rejection
  // stalls, which it reports as NaN itself; a two-sided draw outside [a, b] is
  // also NaN, as a backstop. Requires a < b.
  static double drawTruncatedNormalOrNaN(ext_rng* rng, double m, double s,
                                         double a, double b) {
    if (!std::isfinite(a) && !std::isfinite(b))
      return m + s * ext_rng_simulateStandardNormal(rng);
    if (!std::isfinite(a))
      return ext_rng_simulateUpperTruncatedNormal(rng, m, s, b);
    if (!std::isfinite(b))
      return ext_rng_simulateLowerTruncatedNormal(rng, m, s, a);
    double z = ext_rng_simulateTruncatedNormalScale1(rng, m / s, a / s, b / s);
    double x = s * z;
    // the slack covers only the rounding of s * z at a bound
    double slack = 1e-12 * std::max(std::fabs(a), std::fabs(b));
    return x >= a - slack && x <= b + slack
      ? x : std::numeric_limits<double>::quiet_NaN();
  }

  // The truncated draw with its result held inside [a, b]: a degenerate
  // interval returns its point without drawing, a stalled tail rejection the
  // clamped mean, and an interval crossed by rounding (a > b, which a feasible
  // state reaches only through the ulps a draw can land past its bound) its
  // midpoint, so the clamp never runs with lo > hi.
  static double drawTruncatedNormal(ext_rng* rng, double m, double s, double a,
                                    double b) {
    if (!(a < b)) return a <= b ? a : 0.5 * (a + b);
    double x = drawTruncatedNormalOrNaN(rng, m, s, a, b);
    return std::clamp(std::isnan(x) ? m : x, a, b);
  }

  // A leaf's conditional mean and sd given its data: an empty leaf has none,
  // so its conditional is its prior, read without the node's statistics.
  void leafPosterior(const Node& node, double residualVariance,
                     double priorStdDev, double* mean, double* stdDev) const {
    if (node.numObservations() == 0) {
      *mean = 0.0;
      *stdDev = priorStdDev;
      return;
    }
    posterior(node.sumWeights, node.sumWeightedResponse, residualVariance,
              priorStdDev, mean, stdDev);
  }

  // ---- the constrained leaf-parameter draw (TreeDrawLeafModel) -------------
  // One leaf's truncated-normal full conditional, shared by the tree-wide sweep
  // and the birth/death redraws. An empty leaf draws its prior truncated to the
  // same bounds, so every leaf stays in the cone. `bottoms` is the leaf set
  // monotoneNeighborBounds walks for frozen neighbors; skip/numSkip exclude
  // co-drawn siblings. Fixed k: the truncated draw carries no clean chi-squared
  // statistic (design section 6), so no sumSquaredParams accumulation.
  void drawOneLeaf(ext_rng* rng, const Tree& tree, std::int32_t leaf,
                   const std::vector<std::int32_t>& bottoms,
                   const std::int32_t* skip, std::size_t numSkip, double k,
                   double residualVariance, double* mu) const {
    double a, b;
    bool constrained;
    monotoneNeighborBounds(tree, *data, directions.data(), bottoms, leaf, mu,
                           skip, numSkip, scratch, &a, &b, &constrained);
    drawOneLeafWithin(rng, tree, leaf, a, b, constrained, k, residualVariance,
                      mu);
  }
  void drawOneLeafWithin(ext_rng* rng, const Tree& tree, std::int32_t leaf,
                         double a, double b, bool constrained, double k,
                         double residualVariance, double* mu) const {
    double m, s;
    leafPosterior(tree.at(leaf), residualVariance, priorSd(k, constrained), &m,
                  &s);
    mu[leaf] = constrained ? drawTruncatedNormal(rng, m, s, a, b)
                           : m + s * ext_rng_simulateStandardNormal(rng);
  }

  // Sequential single-site truncated-normal Gibbs over the tree's leaves,
  // updating the SURVIVING mu block in place (the move phase keeps it feasible
  // through births/deaths).
  // The geometry is a function of the structure alone, so it is built once.
  void drawParametersForTree(ext_rng* rng, const Tree& tree,
                             const std::vector<std::int32_t>& bottoms, double k,
                             double residualVariance, double* mu) const {
    scratch.geometry.build(tree, *data, bottoms);
    for (std::size_t row = 0; row < bottoms.size(); ++row) {
      double a, b;
      bool constrained;
      monotoneBoundsFromGeometry(scratch.geometry, directions.data(),
                                 bottoms.size(), row, mu, nullptr, 0, &a, &b,
                                 &constrained);
      drawOneLeafWithin(rng, tree, bottoms[row], a, b, constrained, k,
                        residualVariance, mu);
    }
  }

  /// Exact draw of a tree's leaf vector from the CONSTRAINED prior, the same
  /// distribution under both priors: per component of the leaf order a
  /// uniform linear extension, with iid (c-inflated) draws sorted into it
  /// (monotoneDrawPriorLeaves). Every count runs before any leaf is written,
  /// and an allocation failure anywhere in the draw reads as the prior draw's
  /// CountOutOfMemory.
  void drawFromPriorForTree(ext_rng* rng, const Tree& tree, double k,
                            double* mu) const {
    try {
      monotoneDrawPriorLeaves(rng, tree, *data, directions.data(),
                              priorSd(k, true), priorSd(k, false), count, mu);
    } catch (const std::bad_alloc&) {
      throw CountOutOfMemory(CountOutOfMemory::Site::priorDraw);
    }
  }

  // The "joint" prior's structure draw keeps a CGM tree only with the
  // probability Z_T that iid unconstrained leaves land in its cone: draw
  // them, each at its own (c-inflated) sd, and test. Counts nothing; the
  // draws are discarded either way.
  bool jointPriorAccepts(ext_rng* rng, const Tree& tree, double k) const {
    scratch.allBottoms.clear();
    tree.fillBottom(0, scratch.allBottoms);
    MonotoneLeafGeometry& geometry = scratch.geometry;
    geometry.build(tree, *data, scratch.allBottoms);
    std::size_t numLeaves = scratch.allBottoms.size();
    jointDraw.assign(tree.nodes.size(), 0.0);
    for (std::size_t l = 0; l < numLeaves; ++l) {
      bool constrained = false;
      for (std::size_t r = 0; r < numLeaves && !constrained; ++r)
        constrained = r != l && geometry.relation(l, r, directions.data()) != 0;
      jointDraw[scratch.allBottoms[l]] =
        priorSd(k, constrained) * ext_rng_simulateStandardNormal(rng);
    }
    for (std::size_t l = 0; l < numLeaves; ++l)
      for (std::size_t r = l + 1; r < numLeaves; ++r) {
        int relation = geometry.relation(l, r, directions.data());
        if (relation == 0) continue;
        double lower = jointDraw[scratch.allBottoms[relation > 0 ? l : r]];
        double upper = jointDraw[scratch.allBottoms[relation > 0 ? r : l]];
        if (lower > upper) return false;
      }
    return true;
  }

  // Redraw of an accepted death's merged leaf: its full conditional
  // truncated to the frozen neighbor bounds. Writing a proper draw (not a
  // deterministic seed) keeps the collapsed move a valid block update so the
  // stationary tree/leaf posterior is exact.
  void redrawAfterDeath(ext_rng* rng, const Tree& tree, std::int32_t leaf,
                        double k, double residualVariance, double* mu) const {
    scratch.allBottoms.clear();
    tree.fillBottom(0, scratch.allBottoms);
    drawOneLeaf(rng, tree, leaf, scratch.allBottoms, nullptr, 0, k,
                residualVariance, mu);
  }

  // Redraw of an accepted birth's two children from their EXACT constrained
  // conditional over the cone {aL <= mu_lower <= bL, aU <= mu_upper <= bU,
  // mu_lower <= mu_upper}: mu_upper from its marginal (drawPairUpper), then
  // mu_lower on [aL, min(bL, mu_upper)], which contains aL <= mu_upper and so
  // is never empty. Empty children draw the same way with their prior in place
  // of a posterior. Both children's slots may hold a recycled node's stale
  // value, so neither is read before it is written: each child's bounds skip
  // its sibling. A split on an unconstrained axis relates neither child to the
  // other, so each takes its own 1-D truncated draw.
  void redrawAfterBirth(ext_rng* rng, const Tree& tree, std::int32_t parent,
                        double k, double residualVariance, double* mu) const {
    scratch.allBottoms.clear();
    tree.fillBottom(0, scratch.allBottoms);
    std::int32_t left = tree.at(parent).leftChild;
    std::int32_t splitVar = tree.at(parent).rule.variableIndex;
    if (directions[splitVar] == 0) {
      redrawLeafFree(rng, tree, left, left + 1, k, residualVariance, mu);
      redrawLeafFree(rng, tree, left + 1, left, k, residualVariance, mu);
      return;
    }
    std::int32_t lower = directions[splitVar] > 0 ? left : left + 1;
    std::int32_t upper = directions[splitVar] > 0 ? left + 1 : left;
    double aL, bL, aU, bU;
    bool cL, cU;
    std::int32_t skipU = upper, skipL = lower;
    monotoneNeighborBounds(tree, *data, directions.data(), scratch.allBottoms,
                           lower, mu, &skipU, 1, scratch, &aL, &bL, &cL);
    monotoneNeighborBounds(tree, *data, directions.data(), scratch.allBottoms,
                           upper, mu, &skipL, 1, scratch, &aU, &bU, &cU);
    double sd = priorSd(k, true);
    double mL, sL, mU, sU;
    leafPosterior(tree.at(lower), residualVariance, sd, &mL, &sL);
    leafPosterior(tree.at(upper), residualVariance, sd, &mU, &sU);
    double muUpper =
      drawPairUpper(rng, mU, sU, std::max(aU, aL), bU, aL, bL, mL, sL);
    mu[lower] = drawTruncatedNormal(rng, mL, sL, aL, std::min(bL, muUpper));
    mu[upper] = muUpper;
  }

  // Cap on drawPairUpper's rejection before it falls back to the inversion.
  static constexpr int pairRejectionMaxTries = 100;

  // The upper leaf of a constrained sibling pair, from its marginal on
  // [lo, hi] (lo = max(aU, aL), hi = bU): density proportional to
  // phi((u - mU) / sU) [Phi((min(bL, u) - mL) / sL) - Phi((aL - mL) / sL)].
  // First a capped rejection off the upper leaf's own truncated normal,
  // accepting in proportion to the lower-leaf mass the candidate admits,
  // which is exact whenever it accepts; when the cap is reached, a candidate
  // comes back nan (a stalled tail draw), or the largest admitted mass
  // underflows, the exact inverse-CDF draw. A mixture of an exact capped
  // rejection and an exact fallback is exact.
  static double drawPairUpper(ext_rng* rng, double mU, double sU, double lo,
                              double hi, double aL, double bL, double mL,
                              double sL) {
    if (!(lo < hi)) return lo <= hi ? lo : 0.5 * (lo + hi);
    double acceptMax = normalMass(aL, std::min(bL, hi), mL, sL);
    if (acceptMax > 0.0) {
      for (int tries = 0; tries < pairRejectionMaxTries; ++tries) {
        double candidate = drawTruncatedNormalOrNaN(rng, mU, sU, lo, hi);
        if (std::isnan(candidate)) break;
        candidate = std::clamp(candidate, lo, hi);
        double admitted = normalMass(aL, std::min(bL, candidate), mL, sL);
        if (ext_rng_simulateContinuousUniform(rng) * acceptMax <= admitted)
          return candidate;
      }
    }
    return drawPairUpperByInversion(rng, mU, sU, lo, hi, aL, bL, mL, sL);
  }

  /// The upper leaf's marginal over a constrained pair, as a log density up
  /// to -log(sU sqrt(2 pi)): log phi((u - mU) / sU) plus the log of the lower
  /// leaf's N(mL, sL^2) mass on [aL, min(bL, u)]. Log-concave (a normal log
  /// density plus a log normal mass of a concave nondecreasing argument) and
  /// nondecreasing up to mU, so monotoneLogConcaveSupport can start from
  /// clamp(mU, lo, hi) at scale min(sU, sL). zA is (aL - mL) / sL.
  struct PairUpperLogDensity {
    double mU, sU, zA, bL, mL, sL;
    double operator()(double u) const {
      double z = (u - mU) / sU;
      return -0.5 * z * z +
             logStandardNormalMass(zA, (std::min(bL, u) - mL) / sL);
    }
  };

  // drawPairUpper's exact fallback: monotoneInvertLogConcave inverts the
  // marginal's CDF. Consumes one uniform. Requires lo < hi.
  static double drawPairUpperByInversion(ext_rng* rng, double mU, double sU,
                                         double lo, double hi, double aL,
                                         double bL, double mL, double sL) {
    PairUpperLogDensity logDensity{mU, sU, (aL - mL) / sL, bL, mL, sL};
    double u = ext_rng_simulateContinuousUniform(rng);
    return monotoneInvertLogConcave(logDensity, lo, hi,
                                    std::clamp(mU, lo, hi), std::min(sU, sL),
                                    u);
  }

  // one child's independent 1-D truncated conditional (unconstrained split axis)
  void redrawLeafFree(ext_rng* rng, const Tree& tree, std::int32_t leaf,
                      std::int32_t sibling, double k, double residualVariance,
                      double* mu) const {
    drawOneLeaf(rng, tree, leaf, scratch.allBottoms, &sibling, 1, k,
                residualVariance, mu);
  }

  // ---- the constrained (truncated) birth/death marginal (ParamScoringLeafModel)
  // The score is I_T(same): the touched leaves' prior times likelihood,
  // integrated over the cone given the frozen leaves, NOT divided by their
  // prior cone mass given those leaves. That division agrees with the
  // whole-tree normalizer only when no touched leaf has a frozen constrained
  // neighbor; under "leaf" the move takes log(Z_T0 / Z_T*) through the
  // NormalizedLeafModel seam instead, and "joint" has no normalizer.
  double logLikelihoodForBranchWithParams(const Tree& tree,
                                          std::int32_t branchIndex,
                                          const double*, const double*,
                                          double k, double residualVariance,
                                          const double* mu) const {
    scratch.branch.clear();
    tree.fillBottom(branchIndex, scratch.branch);
    // The empty-leaf veto is NOT applied here even though this branch owns the
    // whole marginal: it is the caller's (moves.hpp), taken over the same
    // leaves for every leaf model. What survives below is the
    // FEASIBILITY sentinel, a different -HUGE_VAL: an empty constraint cone
    // has no draw at all. A zero-weight leaf's conditional is its prior
    // truncated to the neighbor bounds, so its term is the prior mass of
    // those bounds - finite, and what the constrained forest should sit at
    // where it has nothing to fit.
    scratch.allBottoms.clear();
    tree.fillBottom(0, scratch.allBottoms);

    std::size_t numLeaves = scratch.branch.size();
    if (numLeaves == 2) {
      std::int32_t splitVar = tree.at(branchIndex).rule.variableIndex;
      if (directions[splitVar] != 0) {
        std::int32_t left = tree.at(branchIndex).leftChild;
        std::int32_t lower = directions[splitVar] > 0 ? left : left + 1;
        std::int32_t upper = directions[splitVar] > 0 ? left + 1 : left;
        return twoLeafCoupledLogMarginal(tree, lower, upper, mu, k,
                                         residualVariance);
      }
    }
    // one leaf (birth-old / death-new), two on an unconstrained split, or the
    // >2 of a change/swap (outside the v1 move set): a product of independent
    // 1-D constrained marginals over the frozen outside neighbors. Exact for
    // the birth/death cases; for change/swap it still rejects an infeasible
    // arrangement (any empty bound gives the sentinel).
    double sum = 0.0;
    for (std::int32_t leaf : scratch.branch) {
      double term =
        oneLeafLogMarginal(tree, leaf, mu, k, residualVariance, scratch.branch);
      if (term == -HUGE_VAL) return -HUGE_VAL;
      sum += term;
    }
    return sum;
  }

  double oneLeafLogMarginal(const Tree& tree, std::int32_t leaf,
                            const double* mu, double k, double residualVariance,
                            const std::vector<std::int32_t>& skip) const {
    double a, b;
    bool constrained;
    monotoneNeighborBounds(tree, *data, directions.data(), scratch.allBottoms, leaf, mu,
                           skip.data(), skip.size(), scratch, &a, &b,
                           &constrained);
    if (a > b) return -HUGE_VAL;
    const Node& node = tree.at(leaf);
    double kEff = constrained ? k / cInflation : k;
    double base = ConstantGaussianLeaf{scale}.logIntegratedLikelihood(
      kEff, residualVariance, node.sumWeights, node.sumWeightedResponse);
    if (!constrained) return base;
    double sd = priorSd(k, true);
    double m, s;
    posterior(node.sumWeights, node.sumWeightedResponse, residualVariance, sd,
              &m, &s);
    double logMass = logStandardNormalMass((a - m) / s, (b - m) / s);
    if (logMass == -HUGE_VAL) return -HUGE_VAL;
    return base + logMass;
  }

  // The bivariate constrained-axis marginal: the cone is
  // {aL <= mu_lower <= bL, aR <= mu_upper <= bR, mu_lower <= mu_upper}, so the
  // touched-leaf integral is one 1-D integral over the upper leaf, not a grid
  // (design section 4).
  double twoLeafCoupledLogMarginal(const Tree& tree, std::int32_t lower,
                                   std::int32_t upper, const double* mu, double k,
                                   double residualVariance) const {
    double aL, bL, aR, bR;
    bool cL, cR;
    std::int32_t skipUpper = upper, skipLower = lower;
    monotoneNeighborBounds(tree, *data, directions.data(), scratch.allBottoms, lower, mu,
                           &skipUpper, 1, scratch, &aL, &bL, &cL);
    monotoneNeighborBounds(tree, *data, directions.data(), scratch.allBottoms, upper, mu,
                           &skipLower, 1, scratch, &aR, &bR, &cR);
    const Node& nodeL = tree.at(lower);
    const Node& nodeR = tree.at(upper);
    double kEff = k / cInflation;
    double sd = priorSd(k, true);
    double mL, sL, mR, sR;
    posterior(nodeL.sumWeights, nodeL.sumWeightedResponse, residualVariance, sd,
              &mL, &sL);
    posterior(nodeR.sumWeights, nodeR.sumWeightedResponse, residualVariance, sd,
              &mR, &sR);
    double base =
      ConstantGaussianLeaf{scale}.logIntegratedLikelihood(
        kEff, residualVariance, nodeL.sumWeights, nodeL.sumWeightedResponse) +
      ConstantGaussianLeaf{scale}.logIntegratedLikelihood(
        kEff, residualVariance, nodeR.sumWeights, nodeR.sumWeightedResponse);
    double logCone =
      logConeProbability(std::max(aR, aL), bR, aL, bL, mL, sL, mR, sR);
    if (logCone == -HUGE_VAL) return -HUGE_VAL;
    return base + logCone;
  }

  /// log P(aL <= mu_lower <= min(bL, mu_upper), lowR <= mu_upper <= hiR) for
  /// independent mu_lower ~ N(mL, sL^2), mu_upper ~ N(mR, sR^2), with
  /// lowR >= aL. -HUGE_VAL only on an empty cone (lowR >= hiR or aL >= bL):
  /// with no bound set it is the closed form log Phi((mR - mL) / sqrt(sL^2 +
  /// sR^2)), and otherwise a log integral over the leaf with the smaller sd,
  /// standardized, so the other leaf's mass varies on no finer scale than the
  /// variable's own and rounding the leaf's mean against its sd costs nothing,
  /// taken relative to its peak, so a cone the data contradict by any number
  /// of sd, or a frozen bound far above the lower leaf's mean, stays finite.
  /// Either integrand is log-concave: a normal log density plus a log normal
  /// mass whose bound moves monotonely through a concave (upper leaf) or
  /// convex (lower leaf, reflected) function of the variable.
  static double logConeProbability(double lowR, double hiR, double aL,
                                   double bL, double mL, double sL, double mR,
                                   double sR) {
    if (!(lowR < hiR) || !(aL < bL)) return -HUGE_VAL;
    if (lowR == -HUGE_VAL && hiR == HUGE_VAL && bL == HUGE_VAL)
      return ext_pnorm((mR - mL) / std::sqrt(sL * sL + sR * sR), 0.0, 1.0, 1,
                       1);
    const double logRoot2Pi = 0.5 * std::log(2.0 * std::numbers::pi);
    if (sL < sR) {
      // mu_lower = mL - sL w on [aL, min(bL, hiR)]: the upper leaf's mass on
      // [max(lowR, mu_lower), hiR] is nondecreasing in w, so the density is
      // nondecreasing up to w = 0
      const double zHi = (hiR - mR) / sR;
      auto logDensity = [&](double w) {
        return -0.5 * w * w +
               logStandardNormalMass(
                 (std::max(lowR, mL - sL * w) - mR) / sR, zHi);
      };
      double lo = (mL - std::min(bL, hiR)) / sL, hi = (mL - aL) / sL;
      return monotoneLogIntegrateLogConcave(logDensity, lo, hi,
                                            std::clamp(0.0, lo, hi), 1.0,
                                            (mL - lowR) / sL) -
             logRoot2Pi;
    }
    // mu_upper = mR + sR u on [lowR, hiR]
    const double zA = (aL - mL) / sL;
    auto logDensity = [&](double u) {
      return -0.5 * u * u +
             logStandardNormalMass(zA, (std::min(bL, mR + sR * u) - mL) / sL);
    };
    double lo = (lowR - mR) / sR, hi = (hiR - mR) / sR;
    return monotoneLogIntegrateLogConcave(logDensity, lo, hi,
                                          std::clamp(0.0, lo, hi), 1.0,
                                          (bL - mR) / sR) -
           logRoot2Pi;
  }

  // P(a <= X <= b) for X ~ N(mean, stdDev^2); 0 on an empty interval. An
  // interval above the mean is a difference of upper tails, so a mass deep in
  // the upper tail does not cancel to zero.
  static double normalMass(double a, double b, double mean, double stdDev) {
    double lo = (a - mean) / stdDev, hi = (b - mean) / stdDev;
    if (!(hi > lo)) return 0.0;
    if (lo > 0.0)
      return ext_pnorm(lo, 0.0, 1.0, 0, 0) - ext_pnorm(hi, 0.0, 1.0, 0, 0);
    return gaussianCdf(hi) - gaussianCdf(lo);
  }
};

static_assert(ScalarLeafModel<MonotoneConstantGaussianLeaf>);
static_assert(TreeDrawLeafModel<MonotoneConstantGaussianLeaf>);
static_assert(ParamScoringLeafModel<MonotoneConstantGaussianLeaf>);

// ---- Dense linear-algebra primitives shared by the conjugate leaf models ---
//
// GPGaussianLeaf's kernel solves and LinearGaussianLeaf's ridge normal
// equations, above that leaf's switch (LinearGaussianLeaf::choleskyIsAccurate),
// run the identical dense factorization and triangular solves over row-major
// p x p storage; they live here so both leaves share one copy. Below the
// switch the linear leaf factors its ridge regression by
// ridgeRegressionFactor, last here, whose factor the same solves read. The
// amplitude conditional (combiner.hpp) shares the storage convention through
// the square-root-free pair below.

/// In-place lower Cholesky of a symmetric positive-definite matrix; callers
/// guarantee definiteness - a nugget or noise diagonal, or the linear leaf's
/// ridge where it is large enough against the leaf's sums of squares that
/// rounding cannot cancel it (LinearGaussianLeaf::choleskyIsAccurate) - so
/// there is no failure path.
inline void choleskyDecompose(double* m, std::size_t p) {
  for (std::size_t j = 0; j < p; ++j) {
    double diagonal = m[j * p + j];
    for (std::size_t a = 0; a < j; ++a)
      diagonal -= m[j * p + a] * m[j * p + a];
    diagonal = std::sqrt(diagonal);
    m[j * p + j] = diagonal;
    for (std::size_t i = j + 1; i < p; ++i) {
      double value = m[i * p + j];
      for (std::size_t a = 0; a < j; ++a)
        value -= m[i * p + a] * m[j * p + a];
      m[i * p + j] = value / diagonal;
    }
  }
}

/// Forward solve L x = b in place, b supplied in x.
inline void solveLowerTriangular(const double* l, std::size_t p, double* x) {
  for (std::size_t i = 0; i < p; ++i) {
    double value = x[i];
    for (std::size_t a = 0; a < i; ++a) value -= l[i * p + a] * x[a];
    x[i] = value / l[i * p + i];
  }
}

/// Back solve L' x = b in place, b supplied in x.
inline void solveLowerTriangularTransposed(const double* l, std::size_t p,
                                           double* x) {
  for (std::size_t i = p; i > 0; --i) {
    double value = x[i - 1];
    for (std::size_t a = i; a < p; ++a) value -= l[a * p + (i - 1)] * x[a];
    x[i - 1] = value / l[(i - 1) * p + (i - 1)];
  }
}

/// In-place square-root-free (L D L') factorization of a symmetric positive-
/// definite matrix over the same row-major p x p storage as the Cholesky
/// above: the pivots d_j overwrite the diagonal and the UNIT lower triangle's
/// strict entries overwrite the strict lower triangle. Callers guarantee
/// definiteness, as there.
///
/// It exists beside choleskyDecompose because the two solve arithmetics differ
/// exactly where the amplitude conditional (combiner.hpp) cannot afford them
/// to. Through L L' a scalar system divides twice by sqrt(d), and
/// (x / sqrt(d)) / sqrt(d) is not x / d - measured, about half of random
/// pairs. Through L D L' the unit triangles contribute nothing at p = 1
/// and nothing off the diagonal at an orthogonal design, so the solve reduces
/// to the ONE division per coordinate the scalar conditional writes, and a
/// q-variate draw over an orthogonal basis reproduces q scalar draws bitwise.
inline void unitLowerDecompose(double* m, std::size_t p) {
  for (std::size_t j = 0; j < p; ++j) {
    double pivot = m[j * p + j];
    for (std::size_t a = 0; a < j; ++a)
      pivot -= m[j * p + a] * m[j * p + a] * m[a * p + a];
    m[j * p + j] = pivot;
    for (std::size_t i = j + 1; i < p; ++i) {
      double value = m[i * p + j];
      for (std::size_t a = 0; a < j; ++a)
        value -= m[i * p + a] * m[j * p + a] * m[a * p + a];
      m[i * p + j] = value / pivot;
    }
  }
}

/// Forward solve L x = b in place against an unitLowerDecompose factorization,
/// b supplied in x. L is UNIT lower triangular, so the diagonal - which holds
/// the pivots, not ones - is read by neither solve, and neither divides.
inline void solveUnitLowerTriangular(const double* m, std::size_t p,
                                     double* x) {
  for (std::size_t i = 0; i < p; ++i) {
    double value = x[i];
    for (std::size_t a = 0; a < i; ++a) value -= m[i * p + a] * x[a];
    x[i] = value;
  }
}

/// Back solve L' x = b in place against the same factorization.
inline void solveUnitLowerTriangularTransposed(const double* m, std::size_t p,
                                               double* x) {
  for (std::size_t i = p; i > 0; --i) {
    double value = x[i - 1];
    for (std::size_t a = i; a < p; ++a) value -= m[a * p + (i - 1)] * x[a];
    x[i - 1] = value;
  }
}

/// The square-root factor of a linear leaf's ridge regression, by Householder
/// QR (Gill, Golub, Murray and Saunders 1974, eq. (6)) of the stacked system
///
///   [ W^1/2 X | W^1/2 z ]
///   [ rho0 I  | 0       ]
///
/// over the \p numMembers rows \p members names: X's row i is (1, u_i), u_i
/// the \p numCovariates values in row i of \p covariates (row-major), z_i is
/// \p y[i], w_i is \p weights[i] (1 where \p weights is null), and rho0 is
/// (k / scale) sigma. With p = numCovariates + 1 the reduction leaves [R c]
/// on top, R upper triangular, and in exact arithmetic R'R = X'WX + rho0^2 I
/// = M and R'c = X'Wz = b: R' is M's lower Cholesky factor and c = R'^-1 b,
/// what the normal equations' Cholesky and forward solve give, without
/// forming M. The response rides along as the last column (section 5.2,
/// eq. (26)); the reflections preserve its length, so ||c||^2 is z'Wz less
/// the squares left below c, at most z'Wz up to rounding: the quadratic form
/// stays bounded however ill-conditioned M is.
///
/// Row order moves the rounding, not the value:
/// - Rows of weight 0 are rows of zeros and are skipped.
/// - The row of largest weight goes first, the rest following in member
///   order. A light row first leads every reflector, and the heavy rows are
///   then updated by differences of nearly equal numbers, losing about
///   eps sqrt(w) |x| where the exact remainder is about rho0. Measured: one
///   data row behind a row of weight 1e-300 erred by 8e-2 at k / scale =
///   1e-16, and with the heavy row first by nothing measurable to 1e-20.
/// - The ridge rows go last. Measured: first, a one-row leaf at k / scale =
///   1e-12 erred by 1.1e-5; last, by 3.6e-15. No reflector before step j
///   touches ridge row j, which therefore holds rho0 until step j folds it
///   into |R_jj| >= rho0, to one rounding: wherever rho0 > 0, no pivot is
///   zero, negative or NaN.
///
/// A column's norm is the root of its sum of squares where that sum is a
/// normal double, and otherwise is taken on the column scaled by its largest
/// entry (page 508), which leaves the reflector unchanged. A row of R with a
/// negative diagonal is negated together with its entry of c, which is
/// exact, so the factor's diagonal is positive.
///
/// \param scratch at least (numMembers + p) (p + 1) doubles; overwritten.
/// \param lower receives R' in the row-major lower p x p layout
///   choleskyDecompose leaves, which the triangular solves above read; its
///   strict upper triangle is not written.
/// \param c receives c, p doubles.
inline void ridgeRegressionFactor(const index_t* members,
                                  std::size_t numMembers,
                                  const double* covariates,
                                  std::size_t numCovariates, const double* y,
                                  const double* weights, double rho0,
                                  double* scratch, double* lower, double* c) {
  std::size_t p = numCovariates + 1, ld = numMembers + p;
  auto weightOf = [&](std::size_t m) {
    return weights == nullptr ? 1.0 : weights[members[m]];
  };

  std::size_t heaviest = 0;
  for (std::size_t m = 1; m < numMembers; ++m)
    if (weightOf(m) > weightOf(heaviest)) heaviest = m;

  // [W^1/2 X | W^1/2 z] column-major, the heaviest row first, then the ridge
  std::size_t numRows = 0;
  auto gather = [&](std::size_t m) {
    double w = weightOf(m);
    if (!(w > 0.0)) return;
    std::size_t i = members[m];
    double root = std::sqrt(w);
    scratch[numRows] = root;
    for (std::size_t j = 0; j < numCovariates; ++j)
      scratch[(j + 1) * ld + numRows] =
        root * covariates[i * numCovariates + j];
    scratch[p * ld + numRows] = root * y[i];
    ++numRows;
  };
  if (numMembers > 0) gather(heaviest);
  for (std::size_t m = 0; m < numMembers; ++m)
    if (m != heaviest) gather(m);
  for (std::size_t column = 0; column <= p; ++column)
    for (std::size_t j = 0; j < p; ++j)
      scratch[column * ld + numRows + j] = column == j ? rho0 : 0.0;
  numRows += p;

  // four partial sums, which bound a long column's rounding by about a
  // quarter of one running sum's and let the loop keep four products in flight
  auto dot = [&](const double* a, const double* b, std::size_t from) {
    double partial[4] = {};
    std::size_t r = from;
    for (; r + 4 <= numRows; r += 4)
      for (std::size_t t = 0; t < 4; ++t) partial[t] += a[r + t] * b[r + t];
    double sum = 0.0;
    for (; r < numRows; ++r) sum += a[r] * b[r];
    for (std::size_t t = 0; t < 4; ++t) sum += partial[t];
    return sum;
  };
  for (std::size_t j = 0; j < p; ++j) {
    double* v = scratch + j * ld;
    double sumOfSquares = dot(v, v, j), scaledBy = 1.0;
    if (!std::isnormal(sumOfSquares)) {
      double largest = 0.0;
      for (std::size_t r = j; r < numRows; ++r)
        largest = std::max(largest, std::fabs(v[r]));
      if (largest > 0.0 && largest <= DBL_MAX) {
        for (std::size_t r = j; r < numRows; ++r) v[r] /= largest;
        scaledBy = largest;
        sumOfSquares = dot(v, v, j);
      }
    }
    double norm = std::sqrt(sumOfSquares);
    if (norm == 0.0) {
      // nothing to reduce: only at rho0 = 0
      lower[j * p + j] = 0.0;
      continue;
    }
    // the reflector I - 2 v v' / v'v with v = x - alpha e_j maps the column x
    // to alpha e_j; alpha takes the sign opposite x_j, so v_j does not cancel
    double alpha = v[j] > 0.0 ? -norm : norm;
    double head = v[j] - alpha;
    double vtv = sumOfSquares - v[j] * v[j] + head * head;
    v[j] = head;
    for (std::size_t column = j + 1; column <= p; ++column) {
      double* x = scratch + column * ld;
      double f = 2.0 * dot(v, x, j) / vtv;
      for (std::size_t r = j; r < numRows; ++r) x[r] -= f * v[r];
    }
    lower[j * p + j] = alpha * scaledBy;
  }

  for (std::size_t j = 0; j < p; ++j) {
    double sign = lower[j * p + j] < 0.0 ? -1.0 : 1.0;
    lower[j * p + j] *= sign;
    for (std::size_t column = j + 1; column < p; ++column)
      lower[column * p + j] = sign * scratch[column * ld + j];
    c[j] = sign * scratch[p * ld + j];
  }
}

/// A leaf-covariate standardization: per designated column the center, the
/// scale its values are divided by, and whether the column has spread. A
/// column without spread sits at its center on every training row and is
/// divided by 1, a placeholder no observation set: the leaf reads zero for it
/// throughout, so its slope adds nothing to any training fit and no
/// observation informs it.
struct LeafStandardization {
  std::vector<double> centers, scales;
  std::vector<std::uint8_t> hasSpread;

  bool operator==(const LeafStandardization& other) const {
    return centers == other.centers && scales == other.scales &&
           hasSpread == other.hasSpread;
  }
  bool operator!=(const LeafStandardization& other) const {
    return !(*this == other);
  }

  /// The scales as a state and a host's record hold them: not a number
  /// where a column has no spread, in place of the placeholder 1.
  std::vector<double> recordedScales() const {
    std::vector<double> result = scales;
    for (std::size_t j = 0; j < result.size(); ++j)
      if (!hasSpread[j]) result[j] = std::numeric_limits<double>::quiet_NaN();
    return result;
  }
};

/// Whether a standardized training column - \p n values, \p stride apart -
/// has spread under the scale \p sd it was divided by and the \p center
/// it was taken about (LeafStandardization): false where sd is the
/// placeholder 1 and every row reads zero, or the rows \p rows reads read
/// within rounding of zero, the values, center plus each, within rounding of
/// the center (deviationIsRounding). A column at one value off the center
/// has spread here, its rows all reading that value's distance. A row missing
/// the covariate reads zero, so it counts at the center. The rows are those
/// in the likelihood now, each at its count, every row where fewer than two
/// are in (Sampler::leafRowsNow): whether data inform the slope is a
/// question about the rows that inform it, measured from the center in
/// force.
inline bool standardizedColumnHasSpread(const double* u, std::size_t n,
                                        std::size_t stride, double sd,
                                        double center,
                                        const LeafRows& rows = {}) {
  if (sd != 1.0) return true;
  std::size_t i = 0;
  while (i < n && u[i * stride] == 0.0) ++i;
  if (i == n) return false;
  std::vector<double> values(n);
  for (i = 0; i < n; ++i) values[i] = center + u[i * stride];
  return !deviationIsRounding(values.data(), n, center, rows);
}

/// Whether a supplied \p center states its covariate's center and scale: one
/// that is not a number says nothing, and leaves both to be derived
/// (SuppliedStandardization).
inline bool suppliedCenterStates(double center) { return !std::isnan(center); }

/// Designated column \p j's center and scale as \p supplied gives them, a
/// scale that is not a number read as the placeholder 1; false where it
/// gives none, or a center that states nothing (suppliedCenterStates).
inline bool suppliedMoments(const SuppliedStandardization& supplied,
                            std::size_t j, double* mean, double* sd) {
  if (supplied.centers == nullptr || !suppliedCenterStates(supplied.centers[j]))
    return false;
  *mean = supplied.centers[j];
  *sd = std::isnan(supplied.scales[j]) ? 1.0 : supplied.scales[j];
  return true;
}

/// The counts a read-off reads every row at where it falls back to every row
/// (\p fellBack): \p counts with a count of 0 read as 1, as the mask's
/// fallback reads a masked row, written into \p storage where a row holds 0;
/// \p counts itself otherwise. So 0/1 counts read as the mask does there.
inline const double* fallbackCounts(const double* counts, bool fellBack,
                                    std::size_t n,
                                    std::vector<double>& storage) {
  if (!fellBack || counts == nullptr) return counts;
  std::size_t i = 0;
  while (i < n && counts[i] != 0.0) ++i;
  if (i == n) return counts;
  storage.assign(counts, counts + n);
  for (; i < n; ++i)
    if (storage[i] == 0.0) storage[i] = 1.0;
  return storage.data();
}

/// The rows \p rows names in the likelihood out of \p n: 0 where too few are
/// in (LeafRows::tooFewIn), every row then read.
inline std::size_t leafRowsInCount(const LeafRows& rows, std::size_t n) {
  if (rows.tooFewIn) return 0;
  if (rows.rows == nullptr) return n;
  std::size_t count = 0;
  for (std::size_t i = 0; i < n; ++i) count += rows.rows[i] != 0 ? 1 : 0;
  return count;
}

/// Thrown where a leaf covariate's center and scale cannot be installed: a
/// derivation finds no scale to take over the rows it reads
/// (LeafCovariateReading), one value, none observed, or values whose spread
/// about their center is under the rounding tolerance, with no number in
/// force to keep; or the values and the constants, derived, kept or
/// supplied, leave a row without a finite standardized value
/// (standardizationBreak). covariate is its position among the leaf's
/// covariates and column the store's predictor column; numObservations the
/// rows the values span. For what the rows read hold, numRowsIn counts the
/// rows in the likelihood, 0 where too few were in (LeafRows::tooFewIn) and
/// every row was read; for an infinite or overflowing value, row is its row.
/// The host words the refusal.
struct LeafStandardizationError : std::domain_error {
  /// What the rows read hold, or how the values break.
  enum class Reason : std::uint8_t {
    oneValue,
    noValue,
    rounding,
    infinite,
    infiniteScale,
    zeroScale,
    overflow
  };

  /// A derivation that finds no scale to take.
  LeafStandardizationError(std::size_t covariate_, std::size_t column_,
                           std::size_t numRowsIn_,
                           std::size_t numObservations_, Reason reason_)
    : std::domain_error(describe(reason_)), covariate(covariate_),
      column(column_), numRowsIn(numRowsIn_),
      numObservations(numObservations_), reason(reason_) {}
  /// Values that break under the constants (standardizationBreak).
  LeafStandardizationError(std::size_t covariate_, std::size_t column_,
                           std::size_t numObservations_,
                           const StandardizationBreak& broken)
    : LeafStandardizationError(covariate_, column_, 0, numObservations_,
                               reasonFor(broken.kind)) {
    row = broken.row;
  }

  std::size_t covariate;
  std::size_t column;
  std::size_t numRowsIn;
  std::size_t numObservations;
  Reason reason;
  std::size_t row = 0;

private:
  /// The reason for a break of kind \p kind; only a break is refused, so
  /// \p kind is never Kind::none.
  static Reason reasonFor(StandardizationBreak::Kind kind) {
    using Kind = StandardizationBreak::Kind;
    assert(kind != Kind::none);
    switch (kind) {
    case Kind::infinite: return Reason::infinite;
    case Kind::infiniteScale: return Reason::infiniteScale;
    case Kind::zeroScale: return Reason::zeroScale;
    case Kind::overflow:
    case Kind::none: break;
    }
    return Reason::overflow;
  }
  static const char* describe(Reason reason) {
    switch (reason) {
    case Reason::rounding:
      return "a leaf covariate's values have a spread about their center "
             "under the rounding tolerance over the rows in the likelihood, "
             "so its center and scale cannot be taken from them";
    case Reason::oneValue:
    case Reason::noValue:
      return "a leaf covariate holds fewer than two distinct values over the "
             "rows in the likelihood, so its center and scale cannot be "
             "taken from them";
    case Reason::infinite:
      return "a leaf covariate holds an infinite value, which a leaf cannot "
             "center and scale";
    case Reason::infiniteScale:
    case Reason::zeroScale:
      return "a leaf covariate's scale is not a positive finite number";
    case Reason::overflow:
      break;
    }
    return "a leaf covariate holds a value whose distance from its center, "
           "divided by its scale, overflows a double";
  }
};

/// A LeafStandardizationError thrown by an update over several samplers
/// (updatePredictorPerObservationJointly): sampler is the refusing sampler's
/// position among the call's samplers, and column a predictor column of that
/// sampler's store, which can differ from another sampler's for the same
/// values.
struct JointLeafStandardizationError : LeafStandardizationError {
  JointLeafStandardizationError(const LeafStandardizationError& error,
                                std::size_t sampler_)
    : LeafStandardizationError(error), sampler(sampler_) {}

  std::size_t sampler;
};

/// Refuses covariate \p j's values \p column over \p n rows, predictor column
/// \p columnIndex, where \p center and \p scale leave a row without a finite
/// standardized value (standardizationBreak): the test every install of a
/// leaf covariate's values or constants passes.
///
/// \throws LeafStandardizationError naming the first such row, or the scale.
inline void refuseStandardizationBreak(const double* column, std::size_t n,
                                       std::size_t j, std::size_t columnIndex,
                                       double center, double scale) {
  if (StandardizationBreak broken =
        standardizationBreak(column, n, center, scale))
    throw LeafStandardizationError(j, columnIndex, n, broken);
}

/// Covariate \p j's center and scale, its values \p column over \p n rows,
/// derived over the rows \p rows reads, each at its count where it carries
/// counts (standardizationMomentsForColumn). Where those hold no scale to
/// take, \p placeholder takes the placeholder there, as a gp leaf whose model
/// states its lengthscales does, the kernel width then fixed by the model;
/// otherwise the derivation is refused. Either way the values must gather to
/// a finite value on every row under the constants taken
/// (refuseStandardizationBreak), which is tested first, so an infinite value
/// is named as such whatever the rows read hold.
///
/// \returns the moments; a reading other than spread is the placeholder.
/// \throws LeafStandardizationError where the values break under the
/// constants, or where the rows read hold no scale to take and
/// \p placeholder is false.
inline LeafCovariateMoments deriveLeafMoments(const double* column,
                                              std::size_t n, std::size_t j,
                                              std::size_t columnIndex,
                                              const LeafRows& rows,
                                              bool placeholder) {
  using Reason = LeafStandardizationError::Reason;
  LeafCovariateMoments moments = standardizationMomentsForColumn(column, n,
                                                                 rows);
  refuseStandardizationBreak(column, n, j, columnIndex, moments.center,
                             moments.scale);
  if (moments.hasSpread() || placeholder) return moments;
  Reason reason = moments.reading == LeafCovariateReading::rounding
    ? Reason::rounding
    : moments.reading == LeafCovariateReading::oneValue ? Reason::oneValue
                                                        : Reason::noValue;
  throw LeafStandardizationError(j, columnIndex, leafRowsInCount(rows, n), n,
                                 reason);
}

/// A leaf covariate's center and scale at an install, and where they were
/// read (installedLeafMoments).
struct InstalledLeafMoments {
  double center;
  double scale;
  /// Derived from every row because too few were in (LeafRows::tooFewIn); a
  /// supplied pair or a placeholder is read from no row.
  bool fromAllRows;
};

/// Covariate \p j's center and scale at an install of its values \p column
/// over \p n rows, predictor column \p columnIndex: those \p supplied gives
/// where it gives a center (suppliedMoments), the values tested against them
/// (refuseStandardizationBreak); otherwise derived over the rows \p rows
/// reads, \p placeholder taking the placeholder where they hold no scale
/// (deriveLeafMoments). The one decision every install and its advance test
/// make.
///
/// \throws LeafStandardizationError where the values break under the
/// constants, or where a derivation finds no scale to take and
/// \p placeholder is false.
inline InstalledLeafMoments installedLeafMoments(
  const double* column, std::size_t n, std::size_t j, std::size_t columnIndex,
  const SuppliedStandardization& supplied, const LeafRows& rows,
  bool placeholder) {
  double center, scale;
  if (suppliedMoments(supplied, j, &center, &scale)) {
    refuseStandardizationBreak(column, n, j, columnIndex, center, scale);
    return {center, scale, false};
  }
  LeafCovariateMoments moments =
    deriveLeafMoments(column, n, j, columnIndex, rows, placeholder);
  return {moments.center, moments.scale, rows.tooFewIn && moments.hasSpread()};
}

/// Whether a recorded standardization, \p centers and \p scales, is
/// \p heldCenters and \p heldScales: as many of each, centers equal bit for
/// bit and scales equal as a leaf divides by them, a scale that is not a
/// number as the placeholder 1. A saved gp draw replays only under its own,
/// so an install and a whole-data replacement share this test.
inline bool standardizationIsHeld(const std::vector<double>& centers,
                                  const std::vector<double>& scales,
                                  const std::vector<double>& heldCenters,
                                  const std::vector<double>& heldScales) {
  auto divisor = [](double scale) { return std::isnan(scale) ? 1.0 : scale; };
  if (centers.size() != heldCenters.size() ||
      scales.size() != heldScales.size() || scales.size() != centers.size())
    return false;
  for (std::size_t j = 0; j < centers.size(); ++j)
    if (centers[j] != heldCenters[j] ||
        divisor(scales[j]) != divisor(heldScales[j]))
      return false;
  return true;
}

/// Rewrites one linear leaf's coefficients - its intercept and one slope per
/// covariate - from the standardization \p from to \p to, so that the leaf is
/// the same function of the raw covariates: with centers m, m' and scales s,
/// s', slope_j becomes slope_j s'_j / s_j and the intercept gains
/// slope_j (m'_j - m_j) / s_j. A row missing covariate j is read at the
/// center in force, so its fit moves by that intercept term and by nothing
/// else. A column whose center, scale and mark agree is not touched.
///
/// A side without spread divides by its placeholder scale 1, so with spread
/// on one side only the formula still keeps the leaf the same function.
///
/// \p keepWithoutSpread is for coefficients a chain goes on drawing from: a
/// column j without spread on BOTH sides reads zero on every training row
/// before and after, the intercept alone being the fit, so the block is left
/// as it was built for that column. A draw that is only replayed passes false
/// and takes the formula there too, staying the function it was wherever it
/// is read.
inline void convertLinearCoefficients(double& intercept, double* slopes,
                                      const LeafStandardization& from,
                                      const LeafStandardization& to,
                                      bool keepWithoutSpread) {
  for (std::size_t j = 0; j < from.centers.size(); ++j) {
    if (from.centers[j] == to.centers[j] && from.scales[j] == to.scales[j] &&
        from.hasSpread[j] == to.hasSpread[j])
      continue;
    if (keepWithoutSpread && !from.hasSpread[j] && !to.hasSpread[j]) continue;
    double shift =
      slopes[j] * (to.centers[j] - from.centers[j]) / from.scales[j];
    intercept += shift;
    slopes[j] *= to.scales[j] / from.scales[j];
  }
}

/// Linear Gaussian leaf: each bottom node fits an intercept plus a linear
/// term in q designated ordinal predictor columns, standardized internally
/// to the training mean and sample sd. All q + 1 coefficients are iid
/// N(0, (scale / k)^2), so the marginal over them is a closed-form ridge
/// regression and the conjugate MH moves apply unchanged. The sufficient
/// statistics (U'WU, U'Wz, z'Wz) accumulate per call over the node's index
/// segment - the same O(n_leaf) walk as the constant leaf's variance,
/// widened by (q + 1)^2 - so move rollbacks need no cache invalidation.
/// Missing covariate values enter at the standardized mean (zero); rules on
/// the same column still route the missingness itself. Linear leaves read
/// raw predictor values through ColumnStore::rawColumn: the borrowed matrix
/// normally, gathered copies on a view built with the designation; a view
/// without them is refused upstream.
struct LinearGaussianLeaf {
  static constexpr bool hasVectorParams = true;
  static constexpr bool hasFunctionParams = false;
  double scale = 1.0;  // nodeScale / sqrt(numTrees)

  std::size_t numParams() const { return numCovariates_ + 1; }
  std::size_t numCovariates() const { return numCovariates_; }
  const std::vector<std::size_t>& covariateColumns() const { return columns_; }
  const std::vector<double>& covariateMeans() const { return means_; }
  const std::vector<double>& covariateSds() const { return sds_; }
  /// The centers and scales in force and, read off the gathered training
  /// covariates at the rows \p rows reads, which columns have spread: the
  /// mark is therefore true of whatever values and constants the leaf holds
  /// when it is asked (standardizedColumnHasSpread). One pass over the
  /// training rows per column still at the placeholder scale, and three
  /// where they do not all read zero.
  LeafStandardization standardization(const LeafRows& rows = {}) const {
    LeafStandardization result{means_, sds_, {}};
    result.hasSpread.resize(numCovariates_);
    for (std::size_t j = 0; j < numCovariates_; ++j)
      result.hasSpread[j] = standardizedColumnHasSpread(
        u_.data() + j, numObservations_, numCovariates_, sds_[j], means_[j],
        rows);
    return result;
  }

  /// Whether covariate j's center and scale were last derived over every
  /// row because fewer than two rows were in the likelihood, or fewer than
  /// two distinct response values were: the status a host warns on.
  const std::vector<std::uint8_t>& fromAllRows() const { return fromAllRows_; }

  /// Gather and standardize the designated columns from the store's raw
  /// training values. Standardization constants come from the observed
  /// values of the rows \p rows reads alone, or are the ones \p supplied
  /// gives; a column whose rows read hold no scale to take is refused
  /// (deriveLeafMoments), as are values that do not gather to a finite value
  /// on every row under the constants taken (refuseStandardizationBreak).
  void initialize(const ColumnStore& data, const std::size_t* columns,
                  std::size_t numColumns, std::size_t numChains = 1,
                  const SuppliedStandardization& supplied = {},
                  const LeafRows& rows = {}) {
    numCovariates_ = numColumns;
    columns_.assign(columns, columns + numColumns);
    std::size_t p = numColumns + 1;
    crossproductScratch_.assign(p * p, 0.0);
    projectionScratch_.assign(p, 0.0);
    rowScratch_.assign(p, 0.0);
    statisticsCacheBudget_ =
      statisticsCacheTotalBudgetBytes / (numChains == 0 ? 1 : numChains);
    reinitialize(data, supplied, rows);
  }

  /// Re-derive the standardization constants and covariates for the stored
  /// designation, for whole-data replacement (possibly a new number of
  /// observations): the analog of setData rebuilding the cut grid. The
  /// constants are derived over the rows \p rows reads, on a view its own,
  /// or are the ones \p supplied gives. A derivation over rows holding too
  /// little, or constants the values break under, throws before anything is
  /// regathered past that covariate, so the caller tests first wherever the
  /// leaf must survive it.
  void reinitialize(const ColumnStore& data,
                    const SuppliedStandardization& supplied = {},
                    const LeafRows& rows = {}) {
    clearStatisticsCache();
    std::size_t numColumns = numCovariates_;
    numObservations_ = data.numObservations;
    means_.assign(numColumns, 0.0);
    sds_.assign(numColumns, 1.0);
    fromAllRows_.assign(numColumns, 0);
    u_.resize(numObservations_ * numColumns);
    for (std::size_t j = 0; j < numColumns; ++j) {
      const double* column = data.rawColumn(columns_[j]);
      InstalledLeafMoments moments = installedLeafMoments(
        column, numObservations_, j, columns_[j], supplied, rows, false);
      means_[j] = moments.center;
      sds_[j] = moments.scale;
      fromAllRows_[j] = moments.fromAllRows ? 1 : 0;
      for (std::size_t i = 0; i < numObservations_; ++i)
        u_[i * numColumns + j] =
          isNA(column[i]) ? 0.0 : (column[i] - means_[j]) / sds_[j];
    }
    rebuildTestCovariates(data);
  }

  /// Regather the training covariates under the existing standardization
  /// constants, for the predictor-mutation surface (including rollback,
  /// which restores the old raw values): the prior's calibration is sticky
  /// across in-place value changes. Whole-data replacement re-initializes
  /// instead, refreshing the constants the way setData rebuilds the cut grid.
  void regatherTrainingCovariates(const ColumnStore& data) {
    clearStatisticsCache();
    for (std::size_t j = 0; j < numCovariates_; ++j) {
      const double* column = data.rawColumn(columns_[j]);
      for (std::size_t i = 0; i < numObservations_; ++i)
        u_[i * numCovariates_ + j] =
          isNA(column[i]) ? 0.0 : (column[i] - means_[j]) / sds_[j];
    }
  }

  /// Drop the crossproduct cache when U'WU's other inputs change: the case
  /// weights (setWeights) or the per-sweep Polya-Gamma refresh of a latent
  /// family. Covariate and whole-data mutations clear it through the two
  /// regather paths above.
  void invalidateStatistics() const { clearStatisticsCache(); }

  /// Regather the test covariates under the training standardization; called
  /// whenever the store's test data changes.
  void rebuildTestCovariates(const ColumnStore& data) {
    numTestObservations_ = data.numTestObservations;
    uTest_.assign(numTestObservations_ * numCovariates_, 0.0);
    if (numTestObservations_ == 0) return;
    for (std::size_t j = 0; j < numCovariates_; ++j) {
      const double* column = data.rawTestColumn(columns_[j]);
      // a designated column always serves test raw - dense-backed by the
      // factory's own refusal, and gathered by buildTest where the test store
      // keeps no slice of its own - so this is unreachable for a correctly
      // wired leaf rather than a covariate silently entering at zero
      if (column == nullptr) continue;
      double* u = uTest_.data() + j * numTestObservations_;
      for (std::size_t i = 0; i < numTestObservations_; ++i)
        u[i] = isNA(column[i]) ? 0.0 : (column[i] - means_[j]) / sds_[j];
    }
  }

  double fitForObservation(const double* params, std::size_t i) const {
    double result = params[0];
    for (std::size_t j = 0; j < numCovariates_; ++j)
      result += params[j + 1] * u_[i * numCovariates_ + j];
    return result;
  }

  double fitForTestObservation(const double* params, std::size_t i) const {
    double result = params[0];
    for (std::size_t j = 0; j < numCovariates_; ++j)
      result += params[j + 1] * uTest_[i + j * numTestObservations_];
    return result;
  }

  /// log integral of prod N(z_i; b0 + b'u_i, sigma^2 / w_i) against the
  /// N(0, (scale / k)^2 I) prior on (b0, b), dropping the same terms the
  /// constant leaf drops (z'Wz and the pieces depending only on n and w,
  /// all additive over the member set, so the moves' before/after
  /// comparisons share them). With M = U'WU + tau sigma^2 I and
  /// tau = (k / scale)^2:
  ///   0.5 (q+1) log(tau sigma^2) - 0.5 log det M
  ///     + 0.5 b'M^-1 b / sigma^2,  b = U'Wz,
  /// which reduces exactly to the constant leaf's formula at q = 0. M is
  /// factored by Cholesky or, below the switch (choleskyIsAccurate), by the
  /// square-root factor (scoreBelowSwitch); the draw takes the same side.
  double logIntegratedLikelihoodForNode(const Tree& tree, const double* y,
                                        const double* weights, double k,
                                        double residualVariance,
                                        int32_t nodeIndex) const {
    if (tree.at(nodeIndex).numObservations() == 0) return 0.0;

    std::size_t p = numParams();
    double* crossproduct = crossproductScratch_.data();
    double* projection = projectionScratch_.data();
    accumulateNodeStatistics(tree, y, weights, nodeIndex, crossproduct,
                             projection);
    // the leading entry of U'WU is the members' total weight: with none, no
    // likelihood term reaches the leaf and its marginal is exactly 0, which
    // Cholesky reaches only to rounding and neither factor reaches at k = 0
    if (!(crossproduct[0] > 0.0)) return 0.0;

    double rho0 = (k / scale) * std::sqrt(residualVariance);
    if (pinsCoefficientsAtZero(rho0)) return 0.0;
    double ridge = (k / scale) * (k / scale) * residualVariance;
    for (std::size_t a = 0; a < p; ++a) crossproduct[a * p + a] += ridge;
    if (!choleskyIsAccurate(crossproduct, p, ridge))
      return scoreBelowSwitch(tree, y, weights, residualVariance, nodeIndex,
                              rho0);
    return scoreAboveSwitch(ridge, residualVariance);
  }

  /// (b0, b) | z ~ N(M^-1 b, sigma^2 M^-1): with M = LL' and v = L^-1 b, the
  /// draw is L'^-1 (v + sigma eps) for eps standard normal, drawn in
  /// coordinate order (intercept first). L and v come from Cholesky or,
  /// below the switch (choleskyIsAccurate), from the square-root factor
  /// (factorBelowSwitch), for the same normals; a factor there that
  /// isSetByRounding marks the draw (drewInaccurateLeaf), which is still
  /// taken. Empty leaves zero the block without consuming generator draws,
  /// like the constant leaf's empty-leaf zero; at an infinite k the block is
  /// 0 after the p normals a finite k spends.
  void drawFromPosteriorForNode(ext_rng* rng, const Tree& tree,
                                const double* y, const double* weights,
                                double k, double residualVariance,
                                int32_t nodeIndex, double* out) const {
    std::size_t p = numParams();
    // the draw runs on the settled tree (a rejected move has already rolled
    // back), so this is the one point where a slot that is not a live leaf
    // really is dead rather than mid-proposal
    releaseStaleStatisticsEntries(tree);
    if (tree.at(nodeIndex).numObservations() == 0) {
      for (std::size_t a = 0; a < p; ++a) out[a] = 0.0;
      return;
    }

    double* crossproduct = crossproductScratch_.data();
    accumulateNodeStatistics(tree, y, weights, nodeIndex, crossproduct, out);

    double sigma = std::sqrt(residualVariance);
    double rho0 = (k / scale) * sigma;
    if (pinsCoefficientsAtZero(rho0)) {
      for (std::size_t a = 0; a < p; ++a) {
        ext_rng_simulateStandardNormal(rng);
        out[a] = 0.0;
      }
      return;
    }
    double ridge = (k / scale) * (k / scale) * residualVariance;
    for (std::size_t a = 0; a < p; ++a) crossproduct[a * p + a] += ridge;
    if (choleskyIsAccurate(crossproduct, p, ridge)) {
      factorAboveSwitch(crossproduct, out);
    } else {
      // M's diagonal outlives the factor that overwrites M
      double* diagonal = rowScratch_.data();
      for (std::size_t a = 0; a < p; ++a) diagonal[a] = crossproduct[a * p + a];
      factorBelowSwitch(tree, y, weights, nodeIndex, rho0, crossproduct, out);
      if (isSetByRounding(diagonal, crossproduct, p))
        drewInaccurateLeaf_ = true;
    }
    drawGivenFactor(rng, sigma, crossproduct, out);
  }

  /// Whether a draw since the last clearInaccurateLeaves was of a leaf whose
  /// values rounding, not its rows and prior, would set (isSetByRounding).
  bool drewInaccurateLeaf() const { return drewInaccurateLeaf_; }
  void clearInaccurateLeaves() { drewInaccurateLeaf_ = false; }

  void drawFromPrior(ext_rng* rng, double k, double* out) const {
    std::size_t p = numParams();
    for (std::size_t a = 0; a < p; ++a)
      out[a] = (scale / k) * ext_rng_simulateStandardNormal(rng);
  }

private:
  friend struct TestPeer;

  /// theta*, the smallest ridge relative to M's largest diagonal entry at
  /// which the leaf factors M by Cholesky. Below it rounding of U'WU, of
  /// order eps times its largest entry, is no longer small against the ridge
  /// that keeps M definite: its pivots lose accuracy, and on a leaf whose
  /// covariates have no spread go negative near theta = 1e-16. Cholesky's
  /// score erred by at most 8.2 eps / theta over 92 tied and generic leaves
  /// measured, so by at most about 3.3e-10 at theta* = 25 eps / 1e-9; no
  /// leaf of twelve ordinary fits came within twenty times of it.
  static constexpr double minCholeskyRelativeRidge = 25.0 * DBL_EPSILON / 1e-9;

  /// Whether M, \p m (row-major p x p, holding U'WU + \p ridge I), is
  /// factored by Cholesky: where the ridge is finite and theta = ridge /
  /// max_a M_aa is at least minCholeskyRelativeRidge. Elsewhere the leaf
  /// takes the square-root factor, which a NaN k or sigma reaches too and
  /// propagates through.
  static bool choleskyIsAccurate(const double* m, std::size_t p,
                                 double ridge) {
    double largest = 0.0;
    for (std::size_t a = 0; a < p; ++a)
      largest = std::max(largest, m[a * p + a]);
    return ridge <= DBL_MAX && ridge / largest >= minCholeskyRelativeRidge;
  }

  /// c eps, isSetByRounding's bound on R_jj / sqrt(M_jj), with c = 256 set by
  /// measurement against an 800-digit reference: 7252 draws at k / scale
  /// from 1e-8 to 1e-300, q from 1 to 4 and sigma^2 of 1 and 0.04, on leaves
  /// whose rows determine every coefficient and on leaves of one row, of one
  /// value per covariate, of fewer rows than coefficients, of collinear and
  /// of nearly collinear covariates. Fitted values erred by up to 15 times
  /// eps sqrt(M_jj) / R_jj of their posterior sd. Every draw that erred by
  /// 0.25 posterior sd or 0.25 nats in score had a ratio below 66 eps, and
  /// every one within 1e-4 a ratio above 1660 eps; no draw left to run at
  /// 256 eps erred by more than 0.031 sd or 0.051 nats. Leaves
  /// whose rows determine every coefficient had ratios above 1e13 eps.
  static constexpr double maxRoundingRelativePivot = 256.0 * DBL_EPSILON;

  /// Whether the square-root factor, R' in \p lower (row-major lower p x p,
  /// as ridgeRegressionFactor leaves it), has a direction its leaf's rows set
  /// no better than rounding with the prior weaker still: some R_jj below
  /// maxRoundingRelativePivot sqrt(M_jj), M's diagonal in \p diagonal.
  /// R_jj / sqrt(M_jj) is the sine of the angle between column j of the
  /// stacked system and the span of the columns before it, and R_jj >= rho0,
  /// so a small one says that column j, prior row included, lies within
  /// rounding of the columns before it. The coefficients then reach about
  /// sigma / R_jj, and a fitted value, their sum against covariates of the
  /// size sqrt(M_jj) bounds, cancels to rounding noise of about
  /// eps sqrt(M_jj) / R_jj of its posterior sd, wherever the factor itself is
  /// exact. A column of zeros, a covariate without spread, has R_jj = rho0 =
  /// sqrt(M_jj) and is never one. Not met by a NaN.
  static bool isSetByRounding(const double* diagonal, const double* lower,
                              std::size_t p) {
    bool setByRounding = false;
    for (std::size_t a = 0; a < p; ++a)
      setByRounding |= lower[a * p + a] <
                       maxRoundingRelativePivot * std::sqrt(diagonal[a]);
    return setByRounding;
  }

  /// Whether rho0 = (k / scale) sigma is infinite, k infinite included: the
  /// prior pins the coefficients at zero, so the score takes its limit, 0,
  /// and the draw is 0. A NaN rho0 is not, and propagates.
  static bool pinsCoefficientsAtZero(double rho0) { return std::isinf(rho0); }

  /// Above the switch, L and v = L^-1 b in place of M, \p m (row-major
  /// p x p), and b, \p b: Cholesky and the forward half-solve.
  void factorAboveSwitch(double* m, double* b) const {
    std::size_t p = numParams();
    choleskyDecompose(m, p);
    solveLowerTriangular(m, p, b);
  }

  /// The score above the switch from M in crossproductScratch_ and b in
  /// projectionScratch_, both overwritten: 0.5 p log(ridge) - log det L
  /// + 0.5 |v|^2 / sigma^2 from factorAboveSwitch.
  double scoreAboveSwitch(double ridge, double residualVariance) const {
    std::size_t p = numParams();
    double* crossproduct = crossproductScratch_.data();
    double* projection = projectionScratch_.data();
    factorAboveSwitch(crossproduct, projection);

    double halfLogDet = 0.0;
    for (std::size_t a = 0; a < p; ++a)
      halfLogDet += std::log(crossproduct[a * p + a]);
    // its own loop, as the sum's rounding depends on how it vectorizes
    double quadraticForm = 0.0;
    for (std::size_t a = 0; a < p; ++a)
      quadraticForm += projection[a] * projection[a];

    return 0.5 * static_cast<double>(p) * std::log(ridge) - halfLogDet +
           0.5 * quadraticForm / residualVariance;
  }

  /// The score below the switch from the node's square-root factor R'R = M,
  /// R'c = b (factorBelowSwitch): sum_j (log rho0 - log R_jj)
  /// + 0.5 ||c||^2 / sigma^2, the prior term taken per coordinate so a rho0
  /// near the bottom of the doubles does not underflow against R_jj.
  /// Overwrites crossproductScratch_ and projectionScratch_.
  double scoreBelowSwitch(const Tree& tree, const double* y,
                          const double* weights, double residualVariance,
                          int32_t nodeIndex, double rho0) const {
    std::size_t p = numParams();
    double* lower = crossproductScratch_.data();
    double* c = projectionScratch_.data();
    factorBelowSwitch(tree, y, weights, nodeIndex, rho0, lower, c);
    double logRho0 = std::log(rho0), priorTerm = 0.0, quadraticForm = 0.0;
    for (std::size_t a = 0; a < p; ++a) {
      priorTerm += logRho0 - std::log(lower[a * p + a]);
      quadraticForm += c[a] * c[a];
    }
    return priorTerm + 0.5 * quadraticForm / residualVariance;
  }

  /// The node's square-root factor by ridgeRegressionFactor: R' into
  /// \p lower, row-major p x p as choleskyDecompose leaves L, and c = R'^-1 b
  /// into \p c. Its scratch is sized at first use, so a fit none of whose
  /// leaves crosses the switch holds none.
  void factorBelowSwitch(const Tree& tree, const double* y,
                         const double* weights, int32_t nodeIndex, double rho0,
                         double* lower, double* c) const {
    const Node& node(tree.at(nodeIndex));
    std::size_t numObs = node.numObservations(), p = numParams();
    std::size_t size = (numObs + p) * (p + 1);
    if (factorScratch_.size() < size) factorScratch_.resize(size);
    ridgeRegressionFactor(tree.indices + node.begin, numObs, u_.data(),
                          numCovariates_, y, weights, rho0,
                          factorScratch_.data(), lower, c);
  }

  /// The draw from either side's factor: L'^-1 (v + sigma eps) in place of
  /// v, \p out, for L in \p lower (row-major lower triangle) and eps
  /// standard normal in coordinate order.
  void drawGivenFactor(ext_rng* rng, double sigma, const double* lower,
                       double* out) const {
    std::size_t p = numParams();
    for (std::size_t a = 0; a < p; ++a)
      out[a] += sigma * ext_rng_simulateStandardNormal(rng);
    solveLowerTriangularTransposed(lower, p, out);
  }

  /// Bytes the crossproduct cache holds resident in member lists - vector
  /// capacity, not the live member count the budget prices. A footprint read
  /// for tests; the draw's prune and the store's capacity bound are what keep
  /// the two within a factor of two of each other.
  std::size_t statisticsCacheResidentBytes() const {
    std::size_t bytes = 0;
    for (const TreeStatisticsCache& cache : statisticsCaches_)
      for (const CachedNodeStatistics& entry : cache.nodes)
        bytes += entry.members.capacity() * sizeof(index_t);
    return bytes;
  }

  /// One pass over the node's index segment: crossproduct receives the full
  /// symmetric U'WU (row-major (q+1) x (q+1), leading intercept column) and
  /// projection U'Wz. U'WU is served from the crossproduct cache when the
  /// node's member list matches an entry; the residual-dependent projection
  /// always rescans. A served value is bitwise the fresh scan's, since the
  /// entry was built by the identical fused loop over the same members,
  /// covariates, and weights.
  void accumulateNodeStatistics(const Tree& tree, const double* y,
                                const double* weights, int32_t nodeIndex,
                                double* crossproduct,
                                double* projection) const {
    const Node& node(tree.at(nodeIndex));
    const index_t* rows = tree.indices + node.begin;
    const std::size_t n = node.numObservations(), p = numParams();
    const double* cached = lookupCrossproduct(tree, node, nodeIndex);
    if (cached != nullptr) {
      sumNodeRows<false>(rows, n, y, weights, crossproduct, projection);
      std::memcpy(crossproduct, cached, p * p * sizeof(double));
    } else {
      sumNodeRows<true>(rows, n, y, weights, crossproduct, projection);
      storeCrossproduct(tree, node, nodeIndex, crossproduct);
    }
  }

  /// The most covariates whose sums are taken with their number a constant.
  static constexpr std::size_t maxFixedCovariates = 4;

  /// U'Wz over \p n rows into \p projection and, where \p withCrossproduct,
  /// the full U'WU into \p crossproduct, which is left alone otherwise. The
  /// number of covariates is looked up here, once a node.
  template <bool withCrossproduct>
  void sumNodeRows(const index_t* rows, std::size_t n, const double* y,
                   const double* weights, double* crossproduct,
                   double* projection) const {
    const bool isFixed = [&]<std::size_t... lane>(std::index_sequence<lane...>) {
      return ((numCovariates_ == lane + 1 &&
               (sumRowsOfFixed<lane + 1, withCrossproduct>(
                  rows, n, y, weights, crossproduct, projection),
                true)) ||
              ...);
    }(std::make_index_sequence<maxFixedCovariates>{});
    if (!isFixed)
      sumRowsOfAny<withCrossproduct>(rows, n, y, weights, crossproduct,
                                     projection);
  }

  /// sumNodeRows() for \p q covariates: over a constant count every loop of a
  /// row unrolls and the sums stay in registers. A weighted covariate and its
  /// product with the response are statements apart, as sumRowsOfAny() has
  /// them: a compiler may fuse a product with an add of the same expression,
  /// and both must round alike.
  template <std::size_t q, bool withCrossproduct>
  void sumRowsOfFixed(const index_t* rows, std::size_t n, const double* y,
                      const double* weights,
                      [[maybe_unused]] double* crossproduct,
                      double* projection) const {
    constexpr std::size_t p = q + 1;
    const double* u = u_.data();
    double products[p * p] = {}, projections[p] = {};
    for (std::size_t m = 0; m < n; ++m) {
      const std::size_t i = rows[m];
      const double w = weights == nullptr ? 1.0 : weights[i];
      const double z = y[i];
      double row[p];
      row[0] = 1.0;
      BARTCORE_UNROLL
      for (std::size_t j = 0; j < q; ++j) row[j + 1] = u[i * q + j];
      BARTCORE_UNROLL
      for (std::size_t a = 0; a < p; ++a) {
        const double scaled = w * row[a];
        projections[a] += scaled * z;
        if constexpr (withCrossproduct) {
          BARTCORE_UNROLL
          for (std::size_t b = a; b < p; ++b)
            products[a * p + b] += scaled * row[b];
        }
      }
    }
    std::copy_n(projections, p, projection);
    if constexpr (withCrossproduct) {
      std::copy_n(products, p * p, crossproduct);
      fillLowerTriangle(crossproduct, p);
    }
  }

  /// sumNodeRows() for any number of covariates.
  template <bool withCrossproduct>
  void sumRowsOfAny(const index_t* rows, std::size_t n, const double* y,
                    const double* weights,
                    [[maybe_unused]] double* crossproduct,
                    double* projection) const {
    const std::size_t q = numCovariates_, p = q + 1;
    double* row = rowScratch_.data();
    row[0] = 1.0;
    std::fill_n(projection, p, 0.0);
    if constexpr (withCrossproduct) std::fill_n(crossproduct, p * p, 0.0);
    for (std::size_t m = 0; m < n; ++m) {
      const std::size_t i = rows[m];
      const double w = weights == nullptr ? 1.0 : weights[i];
      const double z = y[i];
      for (std::size_t j = 0; j < q; ++j) row[j + 1] = u_[i * q + j];
      for (std::size_t a = 0; a < p; ++a) {
        const double scaled = w * row[a];
        projection[a] += scaled * z;
        if constexpr (withCrossproduct)
          for (std::size_t b = a; b < p; ++b)
            crossproduct[a * p + b] += scaled * row[b];
      }
    }
    if constexpr (withCrossproduct) fillLowerTriangle(crossproduct, p);
  }

  /// Copies a row-major \p p x \p p matrix's upper triangle onto its lower.
  static void fillLowerTriangle(double* matrix, std::size_t p) {
    for (std::size_t a = 0; a < p; ++a)
      for (std::size_t b = a + 1; b < p; ++b)
        matrix[b * p + a] = matrix[a * p + b];
  }

  /// One leaf's cached U'WU (row-major p x p), tagged with the exact ordered
  /// member list that built it. Coherence: every lookup re-validates by
  /// comparing that list against tree.indices[begin..end], so any structural
  /// move or rejected-move rollback that alters membership fails the compare
  /// and rebuilds - the key is rollback-stable with no per-move hook. U'WU's
  /// other inputs (covariates, weights) are held fixed within a cache
  /// lifetime by clearing wholesale from the two covariate regathers and from
  /// invalidateStatistics (weights); within a sweep the score and draw phases
  /// see identical weights, so a served value is bitwise the fresh scan's.
  struct CachedNodeStatistics {
    std::vector<index_t> members;
    std::vector<double> crossproduct;  // p * p while members is non-empty
  };
  struct TreeStatisticsCache {
    const Tree* tree = nullptr;
    std::vector<CachedNodeStatistics> nodes;  // arena-indexed
  };

  /// Leaves below this rescan; their U'WU is cheap and churns fast.
  static constexpr std::size_t minCachedLeafSize = 32;
  /// Byte ceiling over cached entries, member lists and crossproducts,
  /// split across chains at initialize; when spent, further leaves rescan
  /// (still correct, just uncached). The ceiling counts live bytes, so it
  /// bounds residency only because the two sources of untracked bytes are
  /// bounded in turn: dead slots are released at the draw, and a live slot's
  /// retained member capacity is held under twice its member count by the
  /// store below. What escapes is sizeof(CachedNodeStatistics) per arena slot
  /// ever touched - kilobytes per tree, not megabytes. The crossproduct is
  /// counted because it grows as q^2 with no cap on q.
  static constexpr std::size_t statisticsCacheTotalBudgetBytes =
    static_cast<std::size_t>(256) << 20;

  /// Bytes an entry of numObs members holds against the budget; an empty
  /// entry holds none, its crossproduct released with its members.
  std::size_t statisticsEntryBytes(std::size_t numObs) const {
    if (numObs == 0) return 0;
    std::size_t p = numParams();
    return numObs * sizeof(index_t) + p * p * sizeof(double);
  }

  TreeStatisticsCache& statisticsCacheForTree(const Tree& tree) const {
    for (TreeStatisticsCache& cache : statisticsCaches_)
      if (cache.tree == &tree) return cache;
    statisticsCaches_.emplace_back();
    statisticsCaches_.back().tree = &tree;
    return statisticsCaches_.back();
  }

  void clearStatisticsCache() const {
    statisticsCaches_.clear();
    statisticsCacheUsedBytes_ = 0;
  }

  /// The node's cached U'WU when its ordered member list matches, else null.
  const double* lookupCrossproduct(const Tree& tree, const Node& node,
                                   int32_t nodeIndex) const {
    std::size_t numObs = node.numObservations();
    if (numObs < minCachedLeafSize) return nullptr;
    TreeStatisticsCache& cache = statisticsCacheForTree(tree);
    std::size_t index = static_cast<std::size_t>(nodeIndex);
    if (index >= cache.nodes.size()) return nullptr;
    const CachedNodeStatistics& entry = cache.nodes[index];
    if (entry.members.size() == numObs &&
        std::memcmp(entry.members.data(), tree.indices + node.begin,
                    numObs * sizeof(index_t)) == 0)
      return entry.crossproduct.data();
    return nullptr;
  }

  /// Record the freshly scanned U'WU for the node, subject to the byte budget.
  void storeCrossproduct(const Tree& tree, const Node& node, int32_t nodeIndex,
                         const double* crossproduct) const {
    std::size_t numObs = node.numObservations();
    if (numObs < minCachedLeafSize) return;
    std::size_t p = numParams();
    TreeStatisticsCache& cache = statisticsCacheForTree(tree);
    std::size_t index = static_cast<std::size_t>(nodeIndex);
    if (index >= cache.nodes.size()) cache.nodes.resize(index + 1);
    CachedNodeStatistics& entry = cache.nodes[index];
    std::size_t oldBytes = statisticsEntryBytes(entry.members.size());
    std::size_t newBytes = statisticsEntryBytes(numObs);
    if (statisticsCacheUsedBytes_ - oldBytes + newBytes >
        statisticsCacheBudget_) {
      if (!entry.members.empty()) {
        statisticsCacheUsedBytes_ -= oldBytes;
        // give the pages back, not just the count: over the budget is
        // exactly where a retained capacity would be least affordable
        std::vector<index_t>().swap(entry.members);
        std::vector<double>().swap(entry.crossproduct);
      }
      return;
    }
    statisticsCacheUsedBytes_ += newBytes - oldBytes;
    // assign alone would park the largest membership this slot ever held for
    // the life of the run - a recycled arena slot that once held half the
    // data keeps 4*n/2 bytes behind a member list of 40. Reallocating when
    // the retained capacity has run to twice the membership bounds the
    // untracked excess at one times the tracked bytes while leaving the
    // common re-store, where membership barely moves, allocation-free.
    if (entry.members.capacity() > 2 * numObs)
      std::vector<index_t>().swap(entry.members);
    entry.members.assign(tree.indices + node.begin, tree.indices + node.end);
    entry.crossproduct.assign(crossproduct, crossproduct + p * p);
  }

  /// True when the arena slot holds a bottom node of the live tree: it is in
  /// the arena, has no children, and its parent chain reaches the root
  /// through links that still claim it. A slot freed by an accepted death
  /// keeps both its invalid left child and its stale parent index, so the
  /// walk up - not isBottom alone - is what tells the two apart.
  static bool isLiveBottomNode(const Tree& tree, std::size_t index) {
    if (index >= tree.nodes.size()) return false;
    int32_t node = static_cast<int32_t>(index);
    if (!tree.at(node).isBottom()) return false;
    while (node != 0) {
      int32_t parent = tree.at(node).parent;
      if (parent == invalidNode) return false;
      int32_t left = tree.at(parent).leftChild;
      if (left != node && left + 1 != node) return false;
      node = parent;
    }
    return true;
  }

  /// Release the entries of slots that are no longer live leaves - interior
  /// nodes an accepted grow left behind, slots an accepted death freed - and
  /// with them the member-list capacity that would otherwise sit in the
  /// arena until the cache is cleared wholesale. Bytes tracked against the
  /// budget go back with them, so the budget prices live leaves only.
  ///
  /// Capacity policy, never a value: every lookup re-validates its member
  /// list, so a released entry can only cost a rescan, and a rescan is
  /// bitwise what the entry would have served.
  void releaseStaleStatisticsEntries(const Tree& tree) const {
    for (TreeStatisticsCache& cache : statisticsCaches_) {
      if (cache.tree != &tree) continue;
      for (std::size_t index = 0; index < cache.nodes.size(); ++index) {
        CachedNodeStatistics& entry = cache.nodes[index];
        if (entry.members.empty() || isLiveBottomNode(tree, index)) continue;
        statisticsCacheUsedBytes_ -= statisticsEntryBytes(entry.members.size());
        std::vector<index_t>().swap(entry.members);
        std::vector<double>().swap(entry.crossproduct);
      }
      return;
    }
  }

  std::size_t numCovariates_ = 0;
  std::size_t numObservations_ = 0;
  std::size_t numTestObservations_ = 0;
  std::vector<std::size_t> columns_;
  std::vector<double> means_, sds_;
  std::vector<std::uint8_t> fromAllRows_;
  std::vector<double> u_;      // standardized, row-major n x q
  std::vector<double> uTest_;  // standardized, column-major numTest x q
  mutable std::vector<TreeStatisticsCache> statisticsCaches_;
  mutable std::size_t statisticsCacheUsedBytes_ = 0;
  std::size_t statisticsCacheBudget_ = statisticsCacheTotalBudgetBytes;
  // Node-statistic scratch sized at initialize, (q + 1)^2, q + 1 and q + 1,
  // the last a row of U during the sums and M's diagonal during a draw below
  // the switch: no cap on q, so it cannot live on the stack. Touched only on
  // the owning chain's thread, as the statistics cache is; the test-row
  // replay reads fitForTestObservation, which needs none.
  mutable std::vector<double> crossproductScratch_ = std::vector<double>(1),
    projectionScratch_ = std::vector<double>(1),
    rowScratch_ = std::vector<double>(1);
  // The square-root factor's stacked system, (n_leaf + q + 1) (q + 2)
  // doubles at the largest leaf below the switch so far; empty in a fit with
  // none.
  mutable std::vector<double> factorScratch_;
  // set by a draw below the switch whose factor isSetByRounding; cleared by
  // the chain at each sweep's start, read by its sweep check
  mutable bool drewInaccurateLeaf_ = false;
};

static_assert(VectorLeafModel<LinearGaussianLeaf>);

/// Gaussian-process leaf: each bottom node fits a smooth function of q
/// designated ordinal predictor columns, standardized internally exactly as
/// the linear leaf's. The leaf function over the standardized covariates u
/// is
///   f ~ GP(0, (scale / k)^2 C),
/// with C a squared-exponential correlation kernel (per-column lengthscales
/// theta plus a small fixed nugget for conditioning), so the prior variance
/// ties to k as the constant and linear leaves do and a constant kernel
/// recovers the constant leaf. The marginal over f is the closed form
/// log N(z; 0, sigma^2 W^-1 + (scale / k)^2 C) - one O(n_leaf^3) Cholesky -
/// so the conjugate MH moves apply unchanged. The drawn function values at
/// the leaf's training rows ARE the parameters and land directly in the
/// per-tree fits; test rows evaluate the conditional mean c(x*)' C^-1 f
/// through per-draw cached weights.
///
/// Leaves larger than maxLeafSize score and draw as constant leaves instead
/// (delegating to ConstantGaussianLeaf's exact math). The alternative -
/// vetoing (scoring -infinity) any leaf over the cap - would deadlock: every
/// tree starts as a single root leaf holding all observations, and a birth
/// splitting one over-cap leaf into two over-cap children can never be
/// accepted when both the current single over-cap leaf and the proposed pair
/// of over-cap children score -infinity. The fallback instead makes oversized
/// regions behave exactly
/// like constant-leaf BART - data-informed splits throughout - with the GP
/// refinement switching on once a leaf falls under the cap; the scoring rule
/// is a deterministic function of leaf membership, so the MH comparisons
/// stay coherent.
///
/// Under the cap every computation reads a leaf's members sorted by
/// observation index, never in the tree's span order: that order depends on
/// the history of accepted moves, and a tree rebuilt from a state, copy or
/// reload holds the same members in another order. A leaf's score, draws and
/// test fits are therefore functions of its membership, and a restored
/// sampler continues its source to rounding.
struct GPGaussianLeaf {
  static constexpr bool hasVectorParams = false;
  static constexpr bool hasFunctionParams = true;
  /// Conditioning jitter on the correlation diagonal; not a modeling knob.
  static constexpr double nugget = 1.0e-6;

  double scale = 1.0;  // nodeScale / sqrt(numTrees)

  std::size_t numCovariates() const { return numCovariates_; }
  /// Leaf evaluations and constant-leaf fallbacks since the last reset.
  GPFallbackTally fallbackTally() const { return tally_; }
  void resetFallbackTally() { tally_ = GPFallbackTally(); }
  const std::vector<std::size_t>& covariateColumns() const { return columns_; }
  const std::vector<double>& covariateMeans() const { return means_; }
  const std::vector<double>& covariateSds() const { return sds_; }
  /// The centers and scales in force and, read off the gathered training
  /// covariates at the rows \p rows reads, which columns have spread: the
  /// mark is therefore true of whatever values and constants the leaf holds
  /// when it is asked (standardizedColumnHasSpread). One pass over the
  /// training rows per column still at the placeholder scale, and three
  /// where they do not all read zero.
  LeafStandardization standardization(const LeafRows& rows = {}) const {
    LeafStandardization result{means_, sds_, {}};
    result.hasSpread.resize(numCovariates_);
    for (std::size_t j = 0; j < numCovariates_; ++j)
      result.hasSpread[j] = standardizedColumnHasSpread(
        u_.data() + j * numObservations_, numObservations_, 1, sds_[j],
        means_[j], rows);
    return result;
  }
  const std::vector<double>& lengthscales() const { return lengthscales_; }
  /// Whether the kernel lengthscales were supplied at creation rather than
  /// derived from the covariates: supplied ones are model, and no state
  /// install replaces them.
  bool lengthscalesAreSupplied() const { return !suppliedLengthscales_.empty(); }
  /// Whether covariate j's center and scale were last derived over every
  /// row because fewer than two rows were in the likelihood, or fewer than
  /// two distinct response values were: the status a host warns on. A
  /// covariate that took the placeholder is not marked.
  const std::vector<std::uint8_t>& fromAllRows() const { return fromAllRows_; }

  /// Gather and standardize the designated columns and fix the kernel
  /// lengthscales: the supplied per-column values (standardized scale) when
  /// non-null, otherwise the median pairwise-distance heuristic over the
  /// standardized values of the rows \p rows reads. \p supplied, a record's,
  /// gives the constants and the heuristic's lengthscales in place of
  /// deriving them; it never makes the lengthscales supplied.
  void initialize(const ColumnStore& data, const std::size_t* columns,
                  std::size_t numColumns, const double* lengthscales,
                  std::size_t maxLeafSize, std::size_t numChains = 1,
                  const SuppliedStandardization& supplied = {},
                  const LeafRows& rows = {}) {
    numCovariates_ = numColumns;
    columns_.assign(columns, columns + numColumns);
    maxLeafSize_ = maxLeafSize;
    kernelCacheBudget_ =
      kernelCacheTotalBudgetBytes / (numChains == 0 ? 1 : numChains);
    if (lengthscales != nullptr)
      suppliedLengthscales_.assign(lengthscales, lengthscales + numColumns);
    else
      suppliedLengthscales_.clear();
    reinitialize(data, supplied, rows);
  }

  /// Re-derive standardization constants, covariates, and (when not
  /// supplied) lengthscales for the stored designation over the rows \p rows
  /// reads, on a view its own; the whole-data analog of the rebuilt cut
  /// grid. Values \p supplied gives are taken in place of derived ones. A
  /// covariate whose rows read hold no scale to take takes the placeholder
  /// where the model states the lengthscales and is refused otherwise
  /// (deriveLeafMoments), as the linear leaf refuses it; values that do not
  /// gather to a finite value on every row under the constants taken are
  /// refused (refuseStandardizationBreak).
  void reinitialize(const ColumnStore& data,
                    const SuppliedStandardization& supplied = {},
                    const LeafRows& rows = {}) {
    clearKernelCaches();
    std::size_t numColumns = numCovariates_;
    numObservations_ = data.numObservations;
    means_.assign(numColumns, 0.0);
    sds_.assign(numColumns, 1.0);
    fromAllRows_.assign(numColumns, 0);
    u_.resize(numObservations_ * numColumns);
    for (std::size_t j = 0; j < numColumns; ++j) {
      const double* column = data.rawColumn(columns_[j]);
      InstalledLeafMoments moments =
        installedLeafMoments(column, numObservations_, j, columns_[j],
                             supplied, rows, lengthscalesAreSupplied());
      means_[j] = moments.center;
      sds_[j] = moments.scale;
      fromAllRows_[j] = moments.fromAllRows ? 1 : 0;
      double* u = u_.data() + j * numObservations_;
      for (std::size_t i = 0; i < numObservations_; ++i)
        u[i] = isNA(column[i]) ? 0.0 : (column[i] - means_[j]) / sds_[j];
    }
    lengthscales_.assign(numColumns, 1.0);
    for (std::size_t j = 0; j < numColumns; ++j)
      lengthscales_[j] = !suppliedLengthscales_.empty()
        ? suppliedLengthscales_[j]
        : supplied.lengthscales != nullptr &&
            !std::isnan(supplied.lengthscales[j])
          ? supplied.lengthscales[j]
          : rows.counts != nullptr
            ? countedMedianPairwiseDistance(u_.data() + j * numObservations_,
                                            numObservations_, rows.rows,
                                            rows.counts)
            : medianPairwiseDistance(u_.data() + j * numObservations_,
                                     numObservations_, rows.rows);
    // sortsByBitmap grows with the member count, so a bitmap it refuses at
    // the largest gp leaf serves no span and stays unallocated
    std::size_t maxMembers = std::min(maxLeafSize_, numObservations_);
    std::size_t numWords = (numObservations_ + 63) / 64;
    memberScratch_.clear();
    memberScratch_.reserve(maxMembers);
    memberBits_.assign(sortsByBitmap(maxMembers, numWords) ? numWords : 0, 0);
    rebuildTestCovariates(data);
  }

  /// Regather the training covariates under the existing standardization
  /// constants and lengthscales, for the predictor-mutation surface; the
  /// prior's calibration is sticky across in-place value changes.
  void regatherTrainingCovariates(const ColumnStore& data) {
    clearKernelCaches();
    for (std::size_t j = 0; j < numCovariates_; ++j) {
      const double* column = data.rawColumn(columns_[j]);
      double* u = u_.data() + j * numObservations_;
      for (std::size_t i = 0; i < numObservations_; ++i)
        u[i] = isNA(column[i]) ? 0.0 : (column[i] - means_[j]) / sds_[j];
    }
  }

  /// Regather the test covariates under the training standardization; called
  /// whenever the store's test data changes.
  void rebuildTestCovariates(const ColumnStore& data) {
    numTestObservations_ = data.numTestObservations;
    uTest_.assign(numTestObservations_ * numCovariates_, 0.0);
    if (numTestObservations_ == 0) return;
    for (std::size_t j = 0; j < numCovariates_; ++j) {
      const double* column = data.rawTestColumn(columns_[j]);
      // a designated column always serves test raw - dense-backed by the
      // factory's own refusal, and gathered by buildTest where the test store
      // keeps no slice of its own - so this is unreachable for a correctly
      // wired leaf rather than a covariate silently entering at zero
      if (column == nullptr) continue;
      double* u = uTest_.data() + j * numTestObservations_;
      for (std::size_t i = 0; i < numTestObservations_; ++i)
        u[i] = isNA(column[i]) ? 0.0 : (column[i] - means_[j]) / sds_[j];
    }
  }

  /// Drop the cached kernels when the trees they were keyed to are rebuilt
  /// whole. Covariate and whole-data mutations clear them through the two
  /// regather paths above.
  void invalidateKernels() const { clearKernelCaches(); }

  /// Holds the kernel lengthscales at \p lengthscales, one per covariate on
  /// the standardized scale, as supplied ones, and drops the cached kernels.
  void setLengthscales(const double* lengthscales) {
    suppliedLengthscales_.assign(lengthscales, lengthscales + numCovariates_);
    lengthscales_ = suppliedLengthscales_;
    clearKernelCaches();
  }

  /// Reset the per-draw prediction cache before one tree's parameter sweep;
  /// draws fill it node by node and the test-fit loop reads it while the
  /// tree's partitions are unchanged.
  void beginTreeDraw(const Tree& tree) const {
    nodeConstant_.assign(tree.nodes.size(), 0.0);
    nodeAlphaOffset_.assign(tree.nodes.size(), -1);
    alphaBuffer_.clear();
    memberBuffer_.clear();
    evictStaleKernelEntries(tree);
  }

  /// score = -0.5 log det V + 0.5 log det(sigma^2 W^-1)
  /// - 0.5 (z' V^-1 z - z'Wz / sigma^2) with V = (scale / k)^2 C +
  /// sigma^2 W^-1, dropping the same terms the constant leaf drops (z'Wz is
  /// the model-free part of z'V^-1 z by Woodbury, added back explicitly
  /// here); a constant kernel reduces this to the constant leaf's formula by
  /// Sherman-Morrison, keeping the maxLeafSize fallback below coherent.
  ///
  /// Where the prior is vague (priorIsVague), k = 0 included, the score is
  /// its expansion as k -> 0, -n log(scale / k) - 0.5 log det C
  /// + 0.5 log det(sigma^2 W^-1) + 0.5 z'Wz / sigma^2, which the formula
  /// above meets to rounding at the threshold and which is -Inf at k = 0, the
  /// constant leaf's value there. A leaf with a row whose noise sigma^2 / w
  /// overflows, a Polya-Gamma latent below about 5.6e-309, is scored in
  /// precision form (scoreInPrecisionForm), every other leaf as above.
  double logIntegratedLikelihoodForNode(const Tree& tree, const double* y,
                                        const double* weights, double k,
                                        double residualVariance,
                                        int32_t nodeIndex) const {
    const Node& node(tree.at(nodeIndex));
    std::size_t numObs = node.numObservations();
    if (numObs == 0) return 0.0;
    ++tally_.evaluations;
    if (numObs > maxLeafSize_) {
      ++tally_.fallbacks;
      ConstantGaussianLeaf fallback{scale};
      return fallback.logIntegratedLikelihoodForNode(tree, y, weights, k,
                                                     residualVariance,
                                                     nodeIndex);
    }
    const index_t* members = sortedMembers(tree, node);
    if (weights != nullptr && anyZeroWeight(members, numObs, weights))
      return logIntegratedLikelihoodOverPositiveWeights(
        tree, members, y, weights, k, residualVariance, nodeIndex, numObs);

    double s2 = (scale / k) * (scale / k);
    // a vague prior's covariance s2 C is infinite: the factor below is of C
    bool vague = priorIsVague(priorVariance(s2));
    double kernelScale = vague ? 1.0 : s2;

    const CachedLeafKernel* entry =
      cachedKernelForNode(tree, members, nodeIndex, numObs);
    if (entry != nullptr) {
      cholV_.resize(numObs * numObs);
      for (std::size_t a = 0; a < numObs * numObs; ++a)
        cholV_[a] = entry->kernel[a] * kernelScale;
    } else {
      gatherLeafCovariates(members, numObs);
      buildKernel(numObs, cholV_);
      for (std::size_t a = 0; a < numObs * numObs; ++a)
        cholV_[a] *= kernelScale;
    }
    if (!vague &&
        noiseOverflows(members, nullptr, numObs, weights, residualVariance))
      return scoreInPrecisionForm(members, nullptr, numObs, y, weights,
                                  residualVariance);
    double logDetNoise = 0.0, responseSumOfSquares = 0.0;
    for (std::size_t r = 0; r < numObs; ++r) {
      std::size_t i = members[r];
      double w = weights == nullptr ? 1.0 : weights[i];
      logDetNoise += logNoise(residualVariance, w);
      if (!vague) cholV_[r * numObs + r] += residualVariance / w;
      responseSumOfSquares += w * y[i] * y[i];
    }
    vectorScratch_.resize(numObs);
    for (std::size_t r = 0; r < numObs; ++r)
      vectorScratch_[r] = y[members[r]];
    return scoreFromKernel(numObs, vague, k, residualVariance, logDetNoise,
                           responseSumOfSquares);
  }

  /// Draws f | z into fits at the leaf's member observations by Matheron's
  /// rule (drawByMatheronsRule), which has exactly the posterior distribution
  /// and needs only the two factorizations already in hand. Consumes n_leaf
  /// standard normals plus one per positive-weight member, assigned to
  /// members in observation-index order; empty leaves consume none and cache
  /// a zero constant. Caches the prediction weights alpha = C^-1 f with their
  /// members for the node and returns the chi-k contribution (f' alpha over
  /// n_leaf coordinates).
  FunctionLeafDrawStats drawFromPosteriorForNode(
    ext_rng* rng, const Tree& tree, const double* y, const double* weights,
    double k, double residualVariance, int32_t nodeIndex,
    double* fits) const {
    const Node& node(tree.at(nodeIndex));
    std::size_t numObs = node.numObservations();
    if (numObs == 0) {
      setConstantCache(nodeIndex, 0.0);
      return FunctionLeafDrawStats();
    }
    ++tally_.evaluations;
    if (numObs > maxLeafSize_) {
      ++tally_.fallbacks;
      ConstantGaussianLeaf fallback{scale};
      double value = fallback.drawFromPosteriorForNode(rng, tree, k,
                                                       residualVariance,
                                                       nodeIndex);
      for (std::size_t m = node.begin; m < node.end; ++m)
        fits[tree.indices[m]] = value;
      setConstantCache(nodeIndex, value);
      return FunctionLeafDrawStats{value * value, 1.0};
    }
    const index_t* members = sortedMembers(tree, node);
    const double* kernel;
    const double* cholK;
    kernelAndFactorForNode(tree, members, nodeIndex, numObs, &kernel, &cholK);
    drawByMatheronsRule(rng, members, numObs, y, weights, k, residualVariance,
                        kernel, cholK);
    for (std::size_t r = 0; r < numObs; ++r)
      fits[members[r]] = fScratch_[r];
    return cacheAlphaForNode(nodeIndex, members, numObs, cholK);
  }

  /// Prior draw f = s L_C eps into fits, with the same prediction cache and
  /// chi-k accounting as the posterior draw; over-cap leaves draw the
  /// constant leaf's prior. Consumes n_leaf standard normals (one over cap,
  /// none when empty).
  FunctionLeafDrawStats drawFromPriorForNode(ext_rng* rng, const Tree& tree,
                                             double k, int32_t nodeIndex,
                                             double* fits) const {
    const Node& node(tree.at(nodeIndex));
    std::size_t numObs = node.numObservations();
    if (numObs == 0) {
      setConstantCache(nodeIndex, 0.0);
      return FunctionLeafDrawStats();
    }
    ++tally_.evaluations;
    if (numObs > maxLeafSize_) {
      ++tally_.fallbacks;
      ConstantGaussianLeaf fallback{scale};
      double value = fallback.drawFromPrior(rng, k);
      for (std::size_t m = node.begin; m < node.end; ++m)
        fits[tree.indices[m]] = value;
      setConstantCache(nodeIndex, value);
      return FunctionLeafDrawStats{value * value, 1.0};
    }

    double s = scale / k;

    const index_t* members = sortedMembers(tree, node);
    const double* kernel;
    const double* cholK;
    kernelAndFactorForNode(tree, members, nodeIndex, numObs, &kernel, &cholK);

    epsScratch_.resize(numObs);
    for (std::size_t r = 0; r < numObs; ++r)
      epsScratch_[r] = ext_rng_simulateStandardNormal(rng);
    fScratch_.resize(numObs);
    for (std::size_t r = 0; r < numObs; ++r) {
      double value = 0.0;
      for (std::size_t a = 0; a <= r; ++a)
        value += cholK[r * numObs + a] * epsScratch_[a];
      fScratch_[r] = s * value;
      fits[members[r]] = fScratch_[r];
    }

    return cacheAlphaForNode(nodeIndex, members, numObs, cholK);
  }

  /// Append one leaf's saved side-channel block (the
  /// computeFunctionBlockOffsets layout) from the live draw cache: the
  /// cached alpha plus the members' plain standardized rows, both in the
  /// observation-index order the draw used; constant-valued nodes (over-cap,
  /// empty) append [0, constant]. Valid under the same freshness condition
  /// as the test-fit evaluation. leafBlockSizeFromCache gives the values it
  /// appends.
  void appendLeafBlockFromCache(const Tree& tree, int32_t nodeIndex,
                                std::vector<double>& blocks) const {
    std::ptrdiff_t offset =
      nodeAlphaOffset_[static_cast<std::size_t>(nodeIndex)];
    if (offset < 0) {
      blocks.push_back(0.0);
      blocks.push_back(nodeConstant_[static_cast<std::size_t>(nodeIndex)]);
      return;
    }
    std::size_t numObs = tree.at(nodeIndex).numObservations();
    blocks.push_back(static_cast<double>(numObs));
    const double* alpha = alphaBuffer_.data() + offset;
    blocks.insert(blocks.end(), alpha, alpha + numObs);
    appendLeafRows(memberBuffer_.data() + offset, numObs, blocks);
  }

  std::size_t leafBlockSizeFromCache(const Tree& tree,
                                     int32_t nodeIndex) const {
    if (nodeAlphaOffset_[static_cast<std::size_t>(nodeIndex)] < 0) return 2;
    return 1 + tree.at(nodeIndex).numObservations() * (1 + numCovariates_);
  }

  /// The same block recomputed from a tree's persisted fits (the fits ARE
  /// the parameters): over-cap leaves append their constant (fits are
  /// uniform there), gp leaves refactor alpha = C^-1 f against the current
  /// covariates. Serves flatten and live prediction between runs, when no
  /// draw cache is fresh.
  void appendLeafBlock(const Tree& tree, int32_t nodeIndex,
                       const double* fits, std::vector<double>& blocks) const {
    const Node& node(tree.at(nodeIndex));
    std::size_t numObs = node.numObservations();
    if (numObs == 0) {
      blocks.push_back(0.0);
      blocks.push_back(0.0);
      return;
    }
    ++tally_.evaluations;
    if (numObs > maxLeafSize_) {
      ++tally_.fallbacks;
      blocks.push_back(0.0);
      blocks.push_back(fits[tree.indices[node.begin]]);
      return;
    }

    const index_t* members = sortedMembers(tree, node);
    gatherLeafCovariates(members, numObs);
    buildKernel(numObs, kernel_);
    cholK_.assign(kernel_.begin(),
                  kernel_.begin() +
                    static_cast<std::ptrdiff_t>(numObs * numObs));
    choleskyDecompose(cholK_.data(), numObs);

    blocks.push_back(static_cast<double>(numObs));
    std::size_t alphaStart = blocks.size();
    for (std::size_t r = 0; r < numObs; ++r)
      blocks.push_back(fits[members[r]]);
    solveLowerTriangular(cholK_.data(), numObs, blocks.data() + alphaStart);
    solveLowerTriangularTransposed(cholK_.data(), numObs,
                             blocks.data() + alphaStart);
    appendLeafRows(members, numObs, blocks);
  }

  /// Conditional mean c(x*)' alpha at one test row from the node's cached
  /// draw; constant-valued nodes (over-cap, empty) return their constant.
  /// Valid only between the node's draw and the next structure change: the
  /// members are read from the draw cache, which pairs each alpha weight
  /// with its observation, and their count from the node.
  double fitForTestObservationForNode(const Tree& tree, int32_t nodeIndex,
                                      std::size_t testIndex) const {
    std::ptrdiff_t offset = nodeAlphaOffset_[static_cast<std::size_t>(nodeIndex)];
    if (offset < 0) return nodeConstant_[static_cast<std::size_t>(nodeIndex)];
    std::size_t numObs = tree.at(nodeIndex).numObservations();
    const double* alpha = alphaBuffer_.data() + offset;
    const index_t* members = memberBuffer_.data() + offset;
    double result = 0.0;
    for (std::size_t r = 0; r < numObs; ++r) {
      std::size_t obs = members[r];
      double distanceSq = 0.0;
      for (std::size_t j = 0; j < numCovariates_; ++j) {
        double difference = (uTest_[testIndex + j * numTestObservations_] -
                             u_[obs + j * numObservations_]) /
                            lengthscales_[j];
        distanceSq += difference * difference;
      }
      result += std::exp(-0.5 * distanceSq) * alpha[r];
    }
    return result;
  }

private:
  /// Median of pairwise absolute differences on the standardized scale over
  /// the rows \p rows marks (null for every row), deterministically
  /// subsampled to at most 512 of them by a stride counted over those rows;
  /// a row missing the covariate counts at its standardized value 0, and
  /// degenerate columns fall back to 1.
  static double medianPairwiseDistance(const double* u, std::size_t n,
                                       const std::uint8_t* rows = nullptr) {
    std::vector<double> values;
    if (rows == nullptr) {
      std::size_t stride = 1 + (n - 1) / 512;
      for (std::size_t i = 0; i < n; i += stride) values.push_back(u[i]);
    } else {
      std::size_t m = 0;
      for (std::size_t i = 0; i < n; ++i) m += rows[i] != 0 ? 1 : 0;
      std::size_t stride = m == 0 ? 1 : 1 + (m - 1) / 512;
      for (std::size_t i = 0, k = 0; i < n; ++i) {
        if (rows[i] == 0) continue;
        if (k % stride == 0) values.push_back(u[i]);
        ++k;
      }
    }
    if (values.size() < 2) return 1.0;
    std::vector<double> distances;
    distances.reserve(values.size() * (values.size() - 1) / 2);
    for (std::size_t a = 0; a < values.size(); ++a)
      for (std::size_t b = a + 1; b < values.size(); ++b)
        distances.push_back(std::fabs(values[a] - values[b]));
    std::sort(distances.begin(), distances.end());
    std::size_t count = distances.size();
    double median = count % 2 == 1
      ? distances[count / 2]
      : 0.5 * (distances[count / 2 - 1] + distances[count / 2]);
    return median > 0.0 ? median : 1.0;
  }

  /// medianPairwiseDistance under frequency weights \p counts: the median
  /// over the pairs of the rows written out that many times, adjacently in
  /// row order, over the rows \p rows marks (null for every row) of positive
  /// count. The subsample is the expansion's: the stride counted over the
  /// total count M, the sampled points every stride-th position of [0, M).
  /// A row covering [C, C + w) of that line carries the length of its
  /// overlap with the unit cells starting at the sampled points, v (w itself
  /// at stride 1); two rows are a pair of weight v_a v_b, and a row's own
  /// copies v (v - 1) / 2 pairs at distance 0 where that is positive. At
  /// whole counts every v is whole and the median is the expansion's,
  /// bitwise; at all-ones counts it is medianPairwiseDistance's. Where more
  /// than 512 rows carry a v, which only counts below 1 allow, those rows
  /// are thinned by a further stride over them. Fewer than two written out
  /// (the v summing below 2) and a median of 0 fall back to 1.
  static double countedMedianPairwiseDistance(const double* u, std::size_t n,
                                              const std::uint8_t* rows,
                                              const double* counts) {
    auto read = [&](std::size_t i) {
      return (rows == nullptr || rows[i] != 0) && counts[i] > 0.0;
    };
    double total = 0.0;
    for (std::size_t i = 0; i < n; ++i)
      if (read(i)) total += counts[i];
    // the expansion's stride over its ceil(total) rows
    double numWritten = std::ceil(total);
    double stride = numWritten < 1.0
      ? 1.0
      : 1.0 + std::floor((numWritten - 1.0) / 512.0);
    std::vector<double> values, weights;
    double start = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      if (!read(i)) continue;
      double end = start + counts[i];
      double v = 0.0;
      if (stride == 1.0) {
        v = counts[i];
      } else {
        for (double cell = std::floor(start / stride) * stride; cell < end;
             cell += stride) {
          double overlap = std::min(end, cell + 1.0) - std::max(start, cell);
          if (overlap > 0.0) v += overlap;
        }
      }
      if (v > 0.0) {
        values.push_back(u[i]);
        weights.push_back(v);
      }
      start = end;
    }
    if (values.size() > 512) {
      std::size_t thin = 1 + (values.size() - 1) / 512;
      std::size_t kept = 0;
      for (std::size_t k = 0; k < values.size(); k += thin, ++kept) {
        values[kept] = values[k];
        weights[kept] = weights[k];
      }
      values.resize(kept);
      weights.resize(kept);
    }
    double sumWeights = 0.0;
    for (double v : weights) sumWeights += v;
    if (sumWeights < 2.0) return 1.0;
    std::vector<std::pair<double, double>> distances;
    distances.reserve(values.size() * (values.size() + 1) / 2);
    for (std::size_t a = 0; a < values.size(); ++a) {
      double self = 0.5 * weights[a] * (weights[a] - 1.0);
      if (self > 0.0) distances.emplace_back(0.0, self);
      for (std::size_t b = a + 1; b < values.size(); ++b)
        distances.emplace_back(std::fabs(values[a] - values[b]),
                               weights[a] * weights[b]);
    }
    std::sort(distances.begin(), distances.end());
    double numPairs = 0.0;
    for (const auto& d : distances) numPairs += d.second;
    // the ranks (from 0) medianPairwiseDistance takes over numPairs pairs:
    // the middle one where it is odd, the middle two where it is even
    double lowRank = std::floor(0.5 * (numPairs - 1.0));
    double highRank = std::floor(0.5 * numPairs);
    auto atRank = [&](double rank) {
      double cumulative = 0.0;
      for (const auto& d : distances) {
        cumulative += d.second;
        if (cumulative > rank) return d.first;
      }
      return distances.back().first;
    };
    double low = atRank(lowRank), high = atRank(highRank);
    double median = lowRank == highRank ? low : 0.5 * (low + high);
    return median > 0.0 ? median : 1.0;
  }

  /// Spans shorter than this sort by comparison.
  static constexpr std::size_t bitmapMinMembers = 16;
  /// Bitmap words a member above which the walk over the words costs more
  /// than a comparison sort of the span.
  static constexpr std::size_t bitmapMaxWordsPerMember = 6;

  /// Whether a span of \p numObs members sorts through a bitmap of
  /// \p numWords words rather than by comparison. Non-decreasing in
  /// \p numObs. It chooses a cost, never a value: a span holds distinct
  /// observations, which have one ascending arrangement.
  static bool sortsByBitmap(std::size_t numObs, std::size_t numWords) {
    return numObs >= bitmapMinMembers &&
           numWords <= bitmapMaxWordsPerMember * numObs;
  }

  /// Fills \p out with the \p numObs members in ascending order by marking
  /// each in memberBits_ and reading the set bits back, one pass over the
  /// bitmap's words. The members are distinct and below numObservations_,
  /// and memberBits_ is allocated; a repeated member would leave \p out
  /// short. Every word read is cleared, so the bitmap is zero on return as
  /// it was on entry.
  void sortMembersByBitmap(const index_t* members, std::size_t numObs,
                           index_t* out) const {
    std::size_t numWords = memberBits_.size();
    assert(numWords == (numObservations_ + 63) / 64);
    std::uint64_t* bits = memberBits_.data();
    for (std::size_t r = 0; r < numObs; ++r) {
      assert(members[r] < numObservations_);
      bits[members[r] >> 6] |= std::uint64_t(1) << (members[r] & 63);
    }
    [[maybe_unused]] const index_t* outEnd = out + numObs;
    for (std::size_t w = 0; w < numWords; ++w) {
      std::uint64_t word = bits[w];
      if (word == 0) continue;
      bits[w] = 0;
      do {
        *out++ = static_cast<index_t>(
          w * 64 + static_cast<std::size_t>(std::countr_zero(word)));
        word &= word - 1;
      } while (word != 0);
    }
    assert(out == outEnd);
  }

  /// Fills \p out with the \p numObs members in ascending order by a
  /// comparison sort.
  static void sortMembersByComparison(const index_t* members,
                                      std::size_t numObs, index_t* out) {
    std::copy(members, members + numObs, out);
    std::sort(out, out + numObs);
  }

  /// A node's members sorted by observation index: the span itself when it
  /// is already in order, otherwise a sorted copy in a scratch that keeps
  /// its capacity; valid until the next call or tree change, and no caller
  /// holds two. The two sorts return the one ascending arrangement of the
  /// span, so which one runs is not observable in the array.
  const index_t* sortedMembers(const Tree& tree, const Node& node) const {
    const index_t* begin = tree.indices + node.begin;
    const index_t* end = tree.indices + node.end;
    if (std::is_sorted(begin, end)) return begin;
    std::size_t numObs = static_cast<std::size_t>(end - begin);
    memberScratch_.resize(numObs);
    index_t* out = memberScratch_.data();
    // the rule alone passes a bitmap of no words, which serves no span
    if (!memberBits_.empty() && sortsByBitmap(numObs, memberBits_.size()))
      sortMembersByBitmap(begin, numObs, out);
    else
      sortMembersByComparison(begin, numObs, out);
    return out;
  }

  /// Leaf rows' standardized covariates pre-divided by the lengthscales,
  /// row-major numObs x q, so the kernel is exp(-0.5 ||row_r - row_c||^2).
  void gatherLeafCovariates(const index_t* members, std::size_t numObs) const {
    leafU_.resize(numObs * numCovariates_);
    for (std::size_t r = 0; r < numObs; ++r) {
      std::size_t obs = members[r];
      for (std::size_t j = 0; j < numCovariates_; ++j)
        leafU_[r * numCovariates_ + j] =
          u_[obs + j * numObservations_] / lengthscales_[j];
    }
  }

  /// Squared-exponential correlation plus the nugget diagonal over the
  /// gathered leaf rows.
  void buildKernel(std::size_t numObs, std::vector<double>& out) const {
    out.resize(numObs * numObs);
    for (std::size_t r = 0; r < numObs; ++r) {
      out[r * numObs + r] = 1.0 + nugget;
      for (std::size_t c = r + 1; c < numObs; ++c) {
        double distanceSq = 0.0;
        for (std::size_t j = 0; j < numCovariates_; ++j) {
          double difference = leafU_[r * numCovariates_ + j] -
                              leafU_[c * numCovariates_ + j];
          distanceSq += difference * difference;
        }
        double value = std::exp(-0.5 * distanceSq);
        out[r * numObs + c] = value;
        out[c * numObs + r] = value;
      }
    }
  }

  void setConstantCache(int32_t nodeIndex, double value) const {
    nodeConstant_[static_cast<std::size_t>(nodeIndex)] = value;
    nodeAlphaOffset_[static_cast<std::size_t>(nodeIndex)] = -1;
  }

  /// Append the members' plain standardized covariate rows (row-major
  /// numObs x q, in the order given; lengthscales NOT baked in - replays
  /// divide) to a saved side-channel block.
  void appendLeafRows(const index_t* members, std::size_t numObs,
                      std::vector<double>& blocks) const {
    for (std::size_t r = 0; r < numObs; ++r) {
      std::size_t obs = members[r];
      for (std::size_t j = 0; j < numCovariates_; ++j)
        blocks.push_back(u_[obs + j * numObservations_]);
    }
  }

  /// alpha = C^-1 f through the correlation Cholesky, appended to the
  /// per-tree buffer with the members it pairs with at the same offset;
  /// returns the chi-k contribution f' alpha.
  FunctionLeafDrawStats cacheAlphaForNode(int32_t nodeIndex,
                                          const index_t* members,
                                          std::size_t numObs,
                                          const double* cholK) const {
    std::size_t offset = alphaBuffer_.size();
    memberBuffer_.insert(memberBuffer_.end(), members, members + numObs);
    alphaBuffer_.insert(alphaBuffer_.end(), fScratch_.begin(),
                        fScratch_.begin() +
                          static_cast<std::ptrdiff_t>(numObs));
    double* alpha = alphaBuffer_.data() + offset;
    solveLowerTriangular(cholK, numObs, alpha);
    solveLowerTriangularTransposed(cholK, numObs, alpha);
    nodeAlphaOffset_[static_cast<std::size_t>(nodeIndex)] =
      static_cast<std::ptrdiff_t>(offset);
    double sumSquared = 0.0;
    for (std::size_t r = 0; r < numObs; ++r)
      sumSquared += fScratch_[r] * alpha[r];
    return FunctionLeafDrawStats{sumSquared,
                                 static_cast<double>(numObs)};
  }

  /// One leaf's cached correlation kernel (nugget included) and its lower
  /// Cholesky factor, tagged with the sorted member list that built it. The
  /// kernel depends only on membership and the fixed lengthscales - not
  /// sigma, k, or the response - so entries survive across sweeps until
  /// an accepted move re-routes observations; every lookup re-validates by
  /// comparing the member list, making a hit bitwise identical to a fresh
  /// build with no invalidation hooks to miss. A vacant slot has an empty
  /// member list.
  struct CachedLeafKernel {
    std::vector<index_t> members;
    std::vector<double> kernel;
    std::vector<double> cholK;  // filled lazily by the first draw
  };
  struct TreeKernelCache {
    const Tree* tree = nullptr;
    std::vector<CachedLeafKernel> nodes;  // arena-indexed
  };

  /// Leaves below this recompute; their kernels are cheap and churn fast.
  static constexpr std::size_t minCachedLeafSize = 32;
  /// Hard byte ceiling over all cached kernels, split evenly across chains
  /// at initialize; when spent, further leaves recompute (still correct,
  /// just uncached).
  static constexpr std::size_t kernelCacheTotalBudgetBytes =
    static_cast<std::size_t>(256) << 20;

  static std::size_t kernelEntryBytes(std::size_t numObs) {
    return numObs * sizeof(index_t) +
           2 * numObs * numObs * sizeof(double);
  }

  TreeKernelCache& kernelCacheForTree(const Tree& tree) const {
    for (TreeKernelCache& cache : kernelCaches_)
      if (cache.tree == &tree) return cache;
    kernelCaches_.emplace_back();
    kernelCaches_.back().tree = &tree;
    return kernelCaches_.back();
  }

  void clearKernelCaches() const {
    kernelCaches_.clear();
    kernelCacheUsedBytes_ = 0;
  }

  /// The validated cache entry for a leaf, building the kernel into a fresh
  /// entry when none matches and the budget allows; null when the leaf is
  /// too small to bother or the budget refuses, in which case the caller
  /// computes into scratch. The returned pointer is valid until the next
  /// cache mutation, which no caller spans.
  CachedLeafKernel* cachedKernelForNode(const Tree& tree,
                                        const index_t* members,
                                        int32_t nodeIndex,
                                        std::size_t numObs) const {
    if (numObs < minCachedLeafSize) return nullptr;
    TreeKernelCache& cache = kernelCacheForTree(tree);
    std::size_t index = static_cast<std::size_t>(nodeIndex);
    if (index >= cache.nodes.size()) cache.nodes.resize(index + 1);
    CachedLeafKernel& entry = cache.nodes[index];
    if (entry.members.size() == numObs &&
        std::memcmp(entry.members.data(), members,
                    numObs * sizeof(index_t)) == 0)
      return &entry;

    std::size_t oldBytes = kernelEntryBytes(entry.members.size());
    std::size_t newBytes = kernelEntryBytes(numObs);
    if (kernelCacheUsedBytes_ - oldBytes + newBytes > kernelCacheBudget_) {
      if (!entry.members.empty()) {
        kernelCacheUsedBytes_ -= oldBytes;
        entry = CachedLeafKernel();
      }
      return nullptr;
    }
    entry = CachedLeafKernel();  // release any stale capacity
    kernelCacheUsedBytes_ -= oldBytes;
    gatherLeafCovariates(members, numObs);
    buildKernel(numObs, entry.kernel);
    // the members are the entry's key, so they go in last: an allocation
    // failure part way leaves an entry no leaf matches
    entry.members.assign(members, members + numObs);
    kernelCacheUsedBytes_ += newBytes;
    return &entry;
  }

  /// The leaf's correlation kernel and lower Cholesky factor for a draw,
  /// served from the cache when possible and computed into the scratch
  /// buffers otherwise; either way the values are bitwise those of a fresh
  /// build.
  void kernelAndFactorForNode(const Tree& tree, const index_t* members,
                              int32_t nodeIndex, std::size_t numObs,
                              const double** kernel,
                              const double** cholK) const {
    CachedLeafKernel* entry =
      cachedKernelForNode(tree, members, nodeIndex, numObs);
    if (entry != nullptr) {
      if (entry->cholK.empty()) {
        entry->cholK.assign(entry->kernel.begin(), entry->kernel.end());
        choleskyDecompose(entry->cholK.data(), numObs);
      }
      *kernel = entry->kernel.data();
      *cholK = entry->cholK.data();
      return;
    }
    gatherLeafCovariates(members, numObs);
    buildKernel(numObs, kernel_);
    cholK_.assign(kernel_.begin(),
                  kernel_.begin() +
                    static_cast<std::ptrdiff_t>(numObs * numObs));
    choleskyDecompose(cholK_.data(), numObs);
    *kernel = kernel_.data();
    *cholK = cholK_.data();
  }

  /// True when any member observation carries a zero weight. Those rows
  /// have infinite noise variance, so they contribute no likelihood and
  /// the leaf takes the positive-subset paths below; the constant and
  /// linear leaves get the same behavior for free by multiplying by w.
  static bool anyZeroWeight(const index_t* members, std::size_t numObs,
                            const double* weights) {
    for (std::size_t r = 0; r < numObs; ++r)
      if (weights[members[r]] == 0.0) return true;
    return false;
  }

  /// The marginal over only the positive-weight members - the exact limit
  /// of infinite noise variance on the rest. Still a deterministic
  /// function of leaf membership and the weights, so MH comparisons stay
  /// coherent; a leaf with no positive-weight members scores 0 like an
  /// empty leaf.
  double logIntegratedLikelihoodOverPositiveWeights(
    const Tree& tree, const index_t* members, const double* y,
    const double* weights, double k, double residualVariance,
    int32_t nodeIndex, std::size_t numObs) const {
    positiveScratch_.clear();
    for (std::size_t r = 0; r < numObs; ++r)
      if (weights[members[r]] > 0.0)
        positiveScratch_.push_back(r);
    std::size_t numPos = positiveScratch_.size();
    if (numPos == 0) return 0.0;

    double s2 = (scale / k) * (scale / k);
    bool vague = priorIsVague(priorVariance(s2));
    double kernelScale = vague ? 1.0 : s2;

    const CachedLeafKernel* entry =
      cachedKernelForNode(tree, members, nodeIndex, numObs);
    const double* kernel;
    if (entry != nullptr) {
      kernel = entry->kernel.data();
    } else {
      gatherLeafCovariates(members, numObs);
      buildKernel(numObs, kernel_);
      kernel = kernel_.data();
    }
    cholV_.resize(numPos * numPos);
    for (std::size_t a = 0; a < numPos; ++a)
      for (std::size_t b = 0; b < numPos; ++b)
        cholV_[a * numPos + b] =
          kernel[positiveScratch_[a] * numObs + positiveScratch_[b]] *
          kernelScale;
    if (!vague && noiseOverflows(members, positiveScratch_.data(), numPos,
                                 weights, residualVariance))
      return scoreInPrecisionForm(members, positiveScratch_.data(), numPos, y,
                                  weights, residualVariance);
    // zero-weight members add nothing to z'Wz, so the positive subset's sum
    // is the full member set's
    double logDetNoise = 0.0, responseSumOfSquares = 0.0;
    for (std::size_t a = 0; a < numPos; ++a) {
      std::size_t i = members[positiveScratch_[a]];
      double w = weights[i];
      logDetNoise += logNoise(residualVariance, w);
      if (!vague) cholV_[a * numPos + a] += residualVariance / w;
      responseSumOfSquares += w * y[i] * y[i];
    }
    vectorScratch_.resize(numPos);
    for (std::size_t a = 0; a < numPos; ++a)
      vectorScratch_[a] = y[members[positiveScratch_[a]]];
    return scoreFromKernel(numPos, vague, k, residualVariance, logDetNoise,
                           responseSumOfSquares);
  }

  /// log(sigma^2 / w), formed from the logarithms where sigma^2 / w
  /// overflows, as it does at a precision w below about 5.6e-309 sigma^2.
  static double logNoise(double residualVariance, double w) {
    const double noise = residualVariance / w;
    return noise != HUGE_VAL ? std::log(noise)
                             : std::log(residualVariance) - std::log(w);
  }

  /// sqrt(sigma^2 / w), formed from the square roots where sigma^2 / w
  /// overflows.
  static double noiseSd(double residualVariance, double w) {
    const double noise = residualVariance / w;
    return noise != HUGE_VAL ? std::sqrt(noise)
                             : std::sqrt(residualVariance) / std::sqrt(w);
  }

  /// Whether the noise variance sigma^2 / w overflows at any of \p numRows
  /// rows, row a being member \p subset[a] (member a where \p subset is
  /// null).
  static bool noiseOverflows(const index_t* members, const std::size_t* subset,
                             std::size_t numRows, const double* weights,
                             double residualVariance) {
    if (weights == nullptr) return false;
    for (std::size_t a = 0; a < numRows; ++a) {
      std::size_t i = members[subset != nullptr ? subset[a] : a];
      if (residualVariance / weights[i] == HUGE_VAL) return true;
    }
    return false;
  }

  /// The score of scoreFromKernel's covariance form in precision form, for a
  /// leaf with a row whose noise sigma^2 / w overflows: such a row is a
  /// Gaussian observation of its fit with precision w / sigma^2 and linear
  /// term w z / sigma^2, both finite as w -> 0 with w z held, where its noise
  /// form cannot be carried. With R = diag(sqrt(w) / sigma) over the rows,
  /// B = I + R s^2 C R, u = R z and h = W z / sigma^2 = R u,
  ///   score = -0.5 log det B + 0.5 (R B^-1 u)' s^2 C h,
  /// the same quantity: V = sigma^2 W^-1/2 B W^-1/2 and
  /// z'Wz / sigma^2 - z'V^-1 z = u'(I - B^-1) u = u'B^-1 R s^2 C R u. Row a is
  /// member \p subset[a] (member a where \p subset is null); cholV_ holds
  /// s^2 C over the rows on entry and B's factor on return.
  double scoreInPrecisionForm(const index_t* members,
                              const std::size_t* subset, std::size_t numRows,
                              const double* y, const double* weights,
                              double residualVariance) const {
    const double sigma = std::sqrt(residualVariance);
    rootPrecision_.resize(numRows);
    vectorScratch_.resize(numRows);
    for (std::size_t a = 0; a < numRows; ++a) {
      std::size_t i = members[subset != nullptr ? subset[a] : a];
      rootPrecision_[a] = std::sqrt(weights[i]) / sigma;
      vectorScratch_[a] = rootPrecision_[a] * y[i];
    }
    precisionScratch_.assign(numRows, 0.0);
    for (std::size_t a = 0; a < numRows; ++a)
      for (std::size_t b = 0; b < numRows; ++b)
        precisionScratch_[a] += cholV_[a * numRows + b] *
                                (rootPrecision_[b] * vectorScratch_[b]);
    for (std::size_t a = 0; a < numRows; ++a) {
      for (std::size_t b = 0; b < numRows; ++b)
        cholV_[a * numRows + b] *= rootPrecision_[a] * rootPrecision_[b];
      cholV_[a * numRows + a] += 1.0;
    }
    choleskyDecompose(cholV_.data(), numRows);
    double halfLogDet = 0.0;
    for (std::size_t a = 0; a < numRows; ++a)
      halfLogDet += std::log(cholV_[a * numRows + a]);
    solveLowerTriangular(cholV_.data(), numRows, vectorScratch_.data());
    solveLowerTriangularTransposed(cholV_.data(), numRows,
                                   vectorScratch_.data());
    double quadraticForm = 0.0;
    for (std::size_t a = 0; a < numRows; ++a)
      quadraticForm +=
        rootPrecision_[a] * vectorScratch_[a] * precisionScratch_[a];
    return -halfLogDet + 0.5 * quadraticForm;
  }

  /// The score of a leaf's \p numRows scored rows from cholV_, holding
  /// s^2 C + sigma^2 W^-1 over them, or C alone where \p vague (s^2
  /// overflowing), and vectorScratch_, holding their responses;
  /// \p logDetNoise and \p responseSumOfSquares are log det(sigma^2 W^-1) and
  /// z'Wz over the same rows. Factors cholV_ and solves vectorScratch_ in
  /// place.
  double scoreFromKernel(std::size_t numRows, bool vague, double k,
                         double residualVariance, double logDetNoise,
                         double responseSumOfSquares) const {
    choleskyDecompose(cholV_.data(), numRows);

    double halfLogDet = 0.0;
    for (std::size_t r = 0; r < numRows; ++r)
      halfLogDet += std::log(cholV_[r * numRows + r]);

    if (vague)
      return -static_cast<double>(numRows) * std::log(scale / k) -
             halfLogDet + 0.5 * logDetNoise +
             0.5 * responseSumOfSquares / residualVariance;

    solveLowerTriangular(cholV_.data(), numRows, vectorScratch_.data());
    double quadraticForm = 0.0;
    for (std::size_t r = 0; r < numRows; ++r)
      quadraticForm += vectorScratch_[r] * vectorScratch_[r];

    return -halfLogDet + 0.5 * logDetNoise -
           0.5 * (quadraticForm - responseSumOfSquares / residualVariance);
  }

  /// A leaf value's prior variance s^2 (1 + nugget), from \p s2 =
  /// (scale / k)^2.
  static double priorVariance(double s2) { return s2 * (1.0 + nugget); }

  /// True where the prior variance \p priorVariance overflows, k = 0
  /// included: the prior is vague and the leaf takes its k -> 0 limit. False
  /// for a NaN k, which the covariance form propagates.
  static bool priorIsVague(double priorVariance) {
    return priorVariance > DBL_MAX;
  }

  /// True where the draw takes the noise form: the prior variance
  /// \p priorVariance exceeds \p minNoise, the smallest noise variance on the
  /// positive-weight members (drawByMatheronsRule).
  static bool takesNoiseForm(double priorVariance, double minNoise) {
    return priorVariance > minNoise;
  }

  /// Matheron's rule, f = f0 + s^2 C V^-1 (z - f0 - e0), conditioning on the
  /// positive-weight members P (every member when none has zero weight), as
  /// zero-weight rows carry no likelihood: f0 ~ N(0, s^2 C) covers every
  /// member (numObs normals in member order), e0 ~ N(0, sigma^2 W_P^-1) and
  /// V = s^2 C_PP + sigma^2 W_P^-1 cover P (numPos more normals). On P the
  /// update is evaluated as (z - e0) - sigma^2 W_P^-1 V^-1 (z - f0 - e0), the
  /// same value since s^2 C_PP V^-1 = I - sigma^2 W_P^-1 V^-1, wherever the
  /// prior variance s^2 (1 + nugget) exceeds the smallest noise variance on
  /// P (takesNoiseForm). There the covariance form cancels f0, of size s,
  /// and loses accuracy as s grows, while the noise form errs by rounding of
  /// z alone; below it the covariance form is the more accurate. Zero-weight
  /// rows keep f0 + s^2 C_ZP V^-1 (z - f0 - e0), and with P empty the draw
  /// is the prior's.
  ///
  /// Where the prior is vague (priorIsVague), the draw on P is the rule's
  /// limit for the same normals, f = z - e0, the flat-prior posterior
  /// N(z, sigma^2 W_P^-1), with f0's normals drawn and left unused; a
  /// zero-weight row's conditional variance is infinite there, so it has no
  /// finite limit and is NaN. A leaf with a positive-weight row whose noise
  /// sigma^2 / w overflows draws in precision form (drawInPrecisionForm).
  ///
  /// \p kernel and \p cholK are the members' C and its lower Cholesky
  /// factor; the draw is left in fScratch_ in member order.
  void drawByMatheronsRule(ext_rng* rng, const index_t* members,
                           std::size_t numObs, const double* y,
                           const double* weights, double k,
                           double residualVariance, const double* kernel,
                           const double* cholK) const {
    auto isPositive = [&](std::size_t r) {
      return weights == nullptr || weights[members[r]] > 0.0;
    };
    positiveScratch_.clear();
    for (std::size_t r = 0; r < numObs; ++r)
      if (isPositive(r)) positiveScratch_.push_back(r);
    std::size_t numPos = positiveScratch_.size();

    double s = scale / k, s2 = s * s, variance = priorVariance(s2);

    epsScratch_.resize(numObs);
    for (std::size_t r = 0; r < numObs; ++r)
      epsScratch_[r] = ext_rng_simulateStandardNormal(rng);

    if (priorIsVague(variance)) {
      fScratch_.assign(numObs, std::numeric_limits<double>::quiet_NaN());
      for (std::size_t r : positiveScratch_) {
        double w = weights == nullptr ? 1.0 : weights[members[r]];
        fScratch_[r] = y[members[r]] - noiseSd(residualVariance, w) *
                                         ext_rng_simulateStandardNormal(rng);
      }
      return;
    }

    fScratch_.resize(numObs);
    for (std::size_t r = 0; r < numObs; ++r) {
      double value = 0.0;
      for (std::size_t a = 0; a <= r; ++a)
        value += cholK[r * numObs + a] * epsScratch_[a];
      fScratch_[r] = s * value;
    }
    if (numPos == 0) return;
    if (noiseOverflows(members, positiveScratch_.data(), numPos, weights,
                       residualVariance)) {
      drawInPrecisionForm(rng, members, numObs, numPos, y, weights,
                          residualVariance, kernel, s2);
      return;
    }

    cholV_.resize(numPos * numPos);
    for (std::size_t a = 0; a < numPos; ++a)
      for (std::size_t b = 0; b < numPos; ++b)
        cholV_[a * numPos + b] =
          s2 * kernel[positiveScratch_[a] * numObs + positiveScratch_[b]];
    double minNoise = HUGE_VAL;
    for (std::size_t a = 0; a < numPos; ++a) {
      double w =
        weights == nullptr ? 1.0 : weights[members[positiveScratch_[a]]];
      double noise = residualVariance / w;
      cholV_[a * numPos + a] += noise;
      minNoise = std::min(minNoise, noise);
    }
    choleskyDecompose(cholV_.data(), numPos);
    bool noiseForm = takesNoiseForm(variance, minNoise);

    // z - f0 - e0 over P, solved in place to V^-1 (z - f0 - e0), and z - e0
    vectorScratch_.resize(numPos);
    responseLessNoiseScratch_.resize(numPos);
    for (std::size_t a = 0; a < numPos; ++a) {
      std::size_t r = positiveScratch_[a];
      double w = weights == nullptr ? 1.0 : weights[members[r]];
      double sd = std::sqrt(residualVariance / w);
      double normal = ext_rng_simulateStandardNormal(rng);
      vectorScratch_[a] = y[members[r]] - fScratch_[r] - sd * normal;
      responseLessNoiseScratch_[a] = y[members[r]] - sd * normal;
    }
    solveLowerTriangular(cholV_.data(), numPos, vectorScratch_.data());
    solveLowerTriangularTransposed(cholV_.data(), numPos,
                                   vectorScratch_.data());

    if (noiseForm) {
      for (std::size_t a = 0; a < numPos; ++a) {
        std::size_t r = positiveScratch_[a];
        double w = weights == nullptr ? 1.0 : weights[members[r]];
        fScratch_[r] = responseLessNoiseScratch_[a] -
                       (residualVariance / w) * vectorScratch_[a];
      }
    }
    // with no zero weight P is every member and C's row is read in place: a
    // gathered row may contract differently, and these draws are pinned
    // bitwise
    for (std::size_t r = 0; r < numObs; ++r) {
      if (noiseForm && isPositive(r)) continue;
      double value = 0.0;
      if (numPos == numObs) {
        for (std::size_t a = 0; a < numObs; ++a)
          value += kernel[r * numObs + a] * vectorScratch_[a];
      } else {
        for (std::size_t a = 0; a < numPos; ++a)
          value +=
            kernel[r * numObs + positiveScratch_[a]] * vectorScratch_[a];
      }
      fScratch_[r] += s2 * value;
    }
  }

  /// Matheron's rule in precision form, for a leaf with a positive-weight
  /// row whose noise sigma^2 / w overflows (scoreInPrecisionForm): with
  /// R = diag(sqrt(w) / sigma) and B = I + R s^2 C_PP R over P,
  /// s^2 C_.P V^-1 (z - f0 - e0) = s^2 C_.P R B^-1 (R (z - f0) - e), e the
  /// standard normals of which e0 = sigma W^-1/2 e, drawn in P's order as the
  /// covariance form draws e0's. Adds the update to f0 in fScratch_.
  void drawInPrecisionForm(ext_rng* rng, const index_t* members,
                           std::size_t numObs, std::size_t numPos,
                           const double* y, const double* weights,
                           double residualVariance, const double* kernel,
                           double s2) const {
    const double sigma = std::sqrt(residualVariance);
    rootPrecision_.resize(numPos);
    for (std::size_t a = 0; a < numPos; ++a)
      rootPrecision_[a] =
        std::sqrt(weights[members[positiveScratch_[a]]]) / sigma;
    cholV_.resize(numPos * numPos);
    for (std::size_t a = 0; a < numPos; ++a) {
      for (std::size_t b = 0; b < numPos; ++b)
        cholV_[a * numPos + b] =
          rootPrecision_[a] *
          (s2 * kernel[positiveScratch_[a] * numObs + positiveScratch_[b]]) *
          rootPrecision_[b];
      cholV_[a * numPos + a] += 1.0;
    }
    choleskyDecompose(cholV_.data(), numPos);
    vectorScratch_.resize(numPos);
    for (std::size_t a = 0; a < numPos; ++a) {
      std::size_t r = positiveScratch_[a];
      vectorScratch_[a] = rootPrecision_[a] * (y[members[r]] - fScratch_[r]) -
                          ext_rng_simulateStandardNormal(rng);
    }
    solveLowerTriangular(cholV_.data(), numPos, vectorScratch_.data());
    solveLowerTriangularTransposed(cholV_.data(), numPos,
                                   vectorScratch_.data());
    for (std::size_t a = 0; a < numPos; ++a)
      vectorScratch_[a] *= rootPrecision_[a];
    for (std::size_t r = 0; r < numObs; ++r) {
      double value = 0.0;
      for (std::size_t a = 0; a < numPos; ++a)
        value += kernel[r * numObs + positiveScratch_[a]] * vectorScratch_[a];
      fScratch_[r] += s2 * value;
    }
  }

  /// Drop entries whose node no longer exists, is no longer a bottom node,
  /// or whose member count changed, keeping the budget for live leaves. An
  /// entry whose count stands but whose members moved stays until its next
  /// lookup, which re-validates against the sorted members and rebuilds; a
  /// comparison here would pay a sort per cached leaf per tree draw, and one
  /// against the unsorted span would evict every leaf whose span is out of
  /// order. Hygiene, not correctness.
  void evictStaleKernelEntries(const Tree& tree) const {
    for (TreeKernelCache& cache : kernelCaches_) {
      if (cache.tree != &tree) continue;
      for (std::size_t index = 0; index < cache.nodes.size(); ++index) {
        CachedLeafKernel& entry = cache.nodes[index];
        if (entry.members.empty()) continue;
        bool live = index < tree.nodes.size();
        if (live) {
          const Node& node(tree.at(static_cast<int32_t>(index)));
          live = node.isBottom() &&
                 node.numObservations() == entry.members.size();
        }
        if (!live) {
          kernelCacheUsedBytes_ -= kernelEntryBytes(entry.members.size());
          entry = CachedLeafKernel();
        }
      }
      break;
    }
  }

  std::size_t numCovariates_ = 0;
  std::size_t numObservations_ = 0;
  std::size_t numTestObservations_ = 0;
  // Leaf member count above which the four GP entry points score and draw the
  // leaf as a CONSTANT leaf instead. The GP draw is cubic in the member count,
  // so this bounds the per-leaf work; the substitution is coherent (a constant
  // kernel reduces the GP score to the constant leaf's formula), which is why
  // it is a fallback and not a refusal. Set from the R surface, so this is a
  // default rather than a limit.
  //
  // It binds in both directions at 256, and neither direction is comfortable.
  // Below it the model is quietly not the one that was asked for: at the
  // default most training rows can sit in a fallen-back leaf. Above it each
  // doubling costs about an order of magnitude - the cubic law compounded by
  // the shrinking fallback share - for accuracy gains that flatten out.
  // Because neither regime announces itself, a fit cannot be read without
  // knowing which one it landed in - which is what tally_ carries out.
  std::size_t maxLeafSize_ = 256;
  // Fallback census over the four entry points above. Plain counters, not
  // atomics: one leaf model belongs to one forest of one chain and no two
  // chains share one, so nothing here is written concurrently and the leaf
  // draw pays an increment rather than a synchronized one. Mutable because
  // every one of those entry points is const.
  mutable GPFallbackTally tally_;
  std::vector<std::size_t> columns_;
  std::vector<double> means_, sds_;
  std::vector<std::uint8_t> fromAllRows_;
  std::vector<double> lengthscales_, suppliedLengthscales_;
  std::vector<double> u_;      // standardized, column-major n x q
  std::vector<double> uTest_;  // standardized, column-major numTest x q
  // per-call scratch and the per-tree-draw prediction cache; mutable because
  // scoring and drawing are logically const, and safe because a leaf model
  // instance belongs to a single chain (one instance per chain, never shared
  // across threads)
  mutable std::vector<double> leafU_;    // row-major numObs x q, / theta
  mutable std::vector<double> kernel_, cholK_, cholV_;
  mutable std::vector<double> epsScratch_, fScratch_, vectorScratch_;
  // z - e0 over the positive-weight members, the noise form's leading term
  mutable std::vector<double> responseLessNoiseScratch_;
  // the precision form's sqrt(w) / sigma by scored row, and s^2 C h
  mutable std::vector<double> rootPrecision_, precisionScratch_;
  mutable std::vector<std::size_t> positiveScratch_;  // w > 0 member offsets
  // sortedMembers' scratch; capacity kept across calls
  mutable std::vector<index_t> memberScratch_;
  // sortMembersByBitmap's bitmap, one bit an observation and all zero
  // between calls; empty where sortsByBitmap refuses every gp leaf of this
  // data
  mutable std::vector<std::uint64_t> memberBits_;
  // the draw cache: alphaBuffer_[o + r] is the weight of observation
  // memberBuffer_[o + r] for a node's offset o, members in ascending index
  mutable std::vector<double> alphaBuffer_;
  mutable std::vector<index_t> memberBuffer_;
  mutable std::vector<double> nodeConstant_;         // arena-indexed
  mutable std::vector<std::ptrdiff_t> nodeAlphaOffset_;  // -1 = constant
  // the cross-sweep kernel cache, keyed by tree address (stable for a
  // chain's lifetime) and node arena index
  mutable std::vector<TreeKernelCache> kernelCaches_;
  mutable std::size_t kernelCacheUsedBytes_ = 0;
  std::size_t kernelCacheBudget_ = kernelCacheTotalBudgetBytes;

  friend struct TestPeer;
};

static_assert(FunctionLeafModel<GPGaussianLeaf>);

/// A cut position of column \p variableIndex in [left, right], each with its
/// weight's share of the range (ColumnStore::cutMass): one integer draw where
/// the cuts are equally likely, the generator use of an unweighted column, and
/// one continuous uniform where they are weighted. The target is formed on the
/// stored values, so on a gap only a few ulps wide a cut's realized share is
/// off its exact width's by about an ulp over the width.
inline int32_t drawCutPosition(const ColumnStore& data, ext_rng* rng,
                               int32_t variableIndex, int32_t left,
                               int32_t right) {
  size_t j = static_cast<size_t>(variableIndex);
  if (!data.cutsWeighted(j))
    return static_cast<int32_t>(
      ext_rng_simulateIntegerUniformInRange(rng, left, right + 1));
  double low = data.cutMass[j][static_cast<size_t>(left)];
  double target = low + ext_rng_simulateContinuousUniform(rng) *
                          data.cutIntervalMass(j, left, right);
  return data.cutAtMass(j, left, right, target);
}

/// Chipman-George-McCulloch tree structure prior. Split-variable selection
/// is uniform over available variables when splitProbabilities is null;
/// otherwise proportional to the supplied weights restricted to available
/// variables. DART points this at its Gibbs-updated probability vector.
struct CGMTreePrior {
  double base = 0.95;
  double power = 2.0;
  const double* splitProbabilities = nullptr;  // length numPredictors, or null
  // pooled-column scratch (reachable set, pattern draw); mutable because
  // rule scoring and drawing are logically const, and safe because a prior
  // instance belongs to a single chain
  mutable std::vector<std::uint64_t> reachableScratch_;
  mutable std::vector<std::uint64_t> patternScratch_;
  // per-variable availability from Tree::collectAvailableVariables
  mutable std::vector<std::uint8_t> availableScratch_;

  /// Whether every node of the tree can split whatever its rules are: a rule
  /// uses up one column at most, and there are more open columns than rules.
  bool everyNodeCanSplit(const Tree& tree) const {
    return openColumns_.size() > tree.nodes.size() / 2;
  }

  /// Whether some column can split at the node.
  bool canSplit(const Tree& tree, const ColumnStore& data,
                int32_t nodeIndex) const {
    const bool can = everyNodeCanSplit(tree);
    assert(!can || tree.hasAnyAvailableVariable(data, nodeIndex));
    return can || tree.hasAnyAvailableVariable(data, nodeIndex);
  }

  /// The probability that a node grows, with its log and its complement's.
  struct Growth {
    double probability, logProbability, logComplement;
  };

  Growth growth(const Tree& tree, const ColumnStore& data,
                int32_t nodeIndex) const {
    if (!canSplit(tree, data, nodeIndex)) return {0.0, -HUGE_VAL, 0.0};
    return growthAtDepth(tree.depthOf(nodeIndex));
  }

  double growthProbability(const Tree& tree, const ColumnStore& data,
                           int32_t nodeIndex) const {
    return growth(tree, data, nodeIndex).probability;
  }

  double splitVariableLogProbability(const Tree& tree, const ColumnStore& data,
                                     int32_t nodeIndex) const {
    if (splitProbabilities == nullptr) {
      const OpenAt open = openAt(tree, data, nodeIndex);
      if (open.count() != 0) return -std::log(static_cast<double>(open.count()));
    }
    availableScratch_.resize(data.numPredictors);
    std::size_t numAvailable =
      tree.collectAvailableVariables(data, nodeIndex, availableScratch_.data());
    if (splitProbabilities == nullptr)
      return -std::log(static_cast<double>(numAvailable));

    double totalProbability = 0.0;
    for (std::size_t j = 0; j < data.numPredictors; ++j)
      if (availableScratch_[j]) totalProbability += splitProbabilities[j];
    return std::log(
      splitProbabilities[tree.at(nodeIndex).rule.variableIndex] / totalProbability);
  }

  /// Categorical rules are uniform over the direction assignments of the
  /// categories reachable at the node that leave neither side empty, both
  /// orientations counted: 2^R - 2 of them. Unreachable categories carry no
  /// probability (their direction bits are pinned to zero by the moves).
  /// Ordinal rules are uniform over the positions of the node's interval, or
  /// in proportion to their weights on a weighted column; every proposal that
  /// draws a position draws it from the same weights (drawCutPosition).
  double ruleForVariableLogProbability(const Tree& tree, const ColumnStore& data,
                                       int32_t nodeIndex) const {
    int32_t variableIndex = tree.at(nodeIndex).rule.variableIndex;
    if (data.splitsBySubset(static_cast<size_t>(variableIndex))) {
      size_t numReachable = tree.reachableCategoryCount(
        data, nodeIndex, variableIndex, reachableScratch_, nullptr);
      // past 54 reachable pow(2, R) - 2 is no longer exact; the closed form
      // is a deterministic function of R, so MH ratios stay consistent
      if (numReachable > 54)
        return -(static_cast<double>(numReachable) * std::log(2.0) +
                 std::log1p(-std::pow(2.0, 1.0 -
                                             static_cast<double>(numReachable))));
      return -std::log(std::pow(2.0, static_cast<double>(numReachable)) - 2.0);
    }
    int32_t left, right;
    tree.splitInterval(data, nodeIndex, variableIndex, &left, &right);
    size_t j = static_cast<size_t>(variableIndex);
    // a weighted column's rule k has probability w_k over the interval's sum
    double logNumRules = data.cutsWeighted(j)
      ? std::log(data.cutIntervalMass(j, left, right)) -
          std::log(data.cutWeight(j, tree.at(nodeIndex).rule.splitIndex()))
      : std::log(static_cast<double>(right - left + 1));
    // a column with missing values widens every rule by its two-way
    // missing direction (the categorical count absorbs the missing
    // category through the reachable mask instead)
    if (data.hasMissing[static_cast<size_t>(variableIndex)])
      logNumRules += std::log(2.0);
    return -logNumRules;
  }

  /// The prior mass ONE grow-from-root categorical candidate carries, the
  /// commensurable sibling of ruleForVariableLogProbability above; the two
  /// derivations sit together deliberately.
  ///
  /// That builder enumerates the partitions of the P categories PRESENT at a
  /// node, not the 2^R - 2 masks. Grouping the masks by the partition they
  /// induce on the present set leaves 2^(A+1) masks per unordered partition
  /// (A = R - P absent positions, both orientations) over 2^(P-1) - 1
  /// partitions, the residual 2^(A+1) - 2 masks being exactly the empty-child
  /// rules, so the variable's whole enumerable family carries
  ///
  ///     M(R, P) = (2^(P-1) - 1) 2^(A+1) / (2^R - 2)
  ///             = (1 - 2^(1-P)) / (1 - 2^(1-R))
  ///
  /// and a candidate carries that spread evenly over the numEmitted the
  /// enumeration emits. Below the cap numEmitted is 2^(P-1) - 1 and this
  /// reduces (to within an ulp) to the per-partition group mass
  /// (1-P) log 2 - log1p(-exp2(1-R)); above it the sorted-prefix family's P - 1
  /// candidates carry the SAME family total, which is what keeps a variable's
  /// realized split mass continuous in its level count rather than dropping
  /// ~100x at a compile-time constant the user cannot see. The retained
  /// prefixes therefore inherit the whole family's mass, which over-weights a
  /// high-cardinality factor by at most (2^(P-1)-1)/(P-1) in the strong-signal
  /// regime, where a likelihood ratio of exp(O(n_node)) decides anyway; the
  /// exact conditional errs by the same factor the other way in the regime
  /// where the prior IS what decides.
  ///
  /// The log1p/exp2 spelling needs no R > 54 branch: exp2(1-R) underflows to
  /// zero harmlessly where pow(2, R) - 2 stops being exact and then overflows.
  static double categoricalGroupLogProbability(size_t numReachable,
                                               size_t numPresent,
                                               double numEmitted) {
    // meaningless outside this range: it returns a "probability" above one at
    // P < 2, and P > R contradicts every present category being reachable
    assert(numPresent >= 2 && numPresent <= numReachable);
    double R = static_cast<double>(numReachable);
    double P = static_cast<double>(numPresent);
    return std::log1p(-std::exp2(1.0 - P)) - std::log1p(-std::exp2(1.0 - R)) -
           std::log(numEmitted);
  }

  double treeLogProbability(const Tree& tree, const ColumnStore& data,
                            int32_t nodeIndex = 0) const {
    const Growth grows = growth(tree, data, nodeIndex);
    if (tree.at(nodeIndex).isBottom()) return grows.logComplement;

    double result = grows.logProbability;
    result += splitVariableLogProbability(tree, data, nodeIndex);
    result += ruleForVariableLogProbability(tree, data, nodeIndex);
    result += treeLogProbability(tree, data, tree.at(nodeIndex).leftChild);
    result += treeLogProbability(tree, data, tree.at(nodeIndex).leftChild + 1);
    return result;
  }

  /// Draws a split variable among those available at the node, in
  /// proportion to splitProbabilities or uniformly where it is null. Returns
  /// invalidVariable where no available column has positive probability,
  /// which a forest's column mask, clearing every column of probability zero,
  /// keeps every caller from reaching.
  int32_t drawSplitVariable(const Tree& tree, const ColumnStore& data,
                            ext_rng* rng, int32_t nodeIndex) const {
    if (splitProbabilities == nullptr) {
      const OpenAt open = openAt(tree, data, nodeIndex);
      if (open.count() != 0)
        return open.column(
          ext_rng_simulateUnsignedIntegerUniformInRange(rng, 0, open.count()));
    }
    availableScratch_.resize(data.numPredictors);
    std::size_t numGood =
      tree.collectAvailableVariables(data, nodeIndex, availableScratch_.data());

    if (splitProbabilities == nullptr) {
      std::size_t variableNumber =
        ext_rng_simulateUnsignedIntegerUniformInRange(rng, 0, numGood);
      std::size_t count = 0;
      for (std::size_t j = 0; j < data.numPredictors; ++j)
        if (availableScratch_[j]) {
          if (count == variableNumber) return static_cast<int32_t>(j);
          ++count;
        }
      return invalidVariable;
    }

    double totalProbability = 0.0;
    for (std::size_t j = 0; j < data.numPredictors; ++j)
      if (availableScratch_[j]) totalProbability += splitProbabilities[j];
    if (!(totalProbability > 0.0)) return invalidVariable;

    double cutoff = ext_rng_simulateContinuousUniform(rng) * totalProbability;
    double runningProbability = 0.0;
    for (std::size_t j = 0; j < data.numPredictors; ++j) {
      if (availableScratch_[j]) {
        runningProbability += splitProbabilities[j];
        if (runningProbability >= cutoff) return static_cast<int32_t>(j);
      }
    }
    return invalidVariable;  // unreachable with valid probabilities
  }

  /// Build a categorical direction mask from a pattern whose bit k gives
  /// the side of the k-th reachable category (ascending); unreachable
  /// categories stay zero (left), the canonical gauge.
  static std::uint64_t categoryDirectionsForPattern(std::uint64_t reachable,
                                                    std::uint64_t pattern) {
    std::uint64_t directions = 0;
    int bit = 0;
    while (reachable != 0) {
      std::uint32_t category = static_cast<std::uint32_t>(
        std::countr_zero(reachable));
      if ((pattern >> bit) & 1u) directions |= 1ull << category;
      reachable &= reachable - 1;
      ++bit;
    }
    return directions;
  }

  /// Uniform over the direction patterns of numReachable categories that
  /// leave neither side empty, drawn bit by bit with the two all-same
  /// patterns rejected: a single range draw of u * (2^R - 2) has only the
  /// generator's granularity, which for wide masks pins the low pattern
  /// bits to functions of the high ones.
  static std::uint64_t drawCategoryPattern(ext_rng* rng, int numReachable) {
    // 63 categories plus the missing pseudo-category can fill the word
    std::uint64_t allRight =
      numReachable >= 64 ? ~0ull : (1ull << numReachable) - 1ull;
    std::uint64_t pattern;
    do {
      pattern = 0;
      for (int bit = 0; bit < numReachable; ++bit)
        if (ext_rng_simulateBernoulli(rng, 0.5) == 1) pattern |= 1ull << bit;
    } while (pattern == 0 || pattern == allRight);
    return pattern;
  }

  /// The pooled-column extension of drawCategoryPattern: the identical
  /// bit-by-bit scheme, one draw per reachable position ascending, the two
  /// all-same patterns rejected.
  static void drawCategoryPatternWide(ext_rng* rng, size_t numReachable,
                                      std::uint64_t* pattern,
                                      size_t numWords) {
    bool degenerate = true;
    while (degenerate) {
      for (size_t w = 0; w < numWords; ++w) pattern[w] = 0;
      for (size_t bit = 0; bit < numReachable; ++bit)
        if (ext_rng_simulateBernoulli(rng, 0.5) == 1)
          pattern[bit >> 6] |= 1ull << (bit & 63u);
      degenerate = maskIsZero(pattern, numWords) ||
                   maskPopcount(pattern, numWords) == numReachable;
    }
  }

  /// The pooled-column extension of categoryDirectionsForPattern.
  static void categoryDirectionsForPatternWide(const std::uint64_t* reachable,
                                               const std::uint64_t* pattern,
                                               std::uint64_t* directions,
                                               size_t numWords) {
    for (size_t w = 0; w < numWords; ++w) directions[w] = 0;
    size_t bit = 0;
    for (size_t w = 0; w < numWords; ++w) {
      std::uint64_t remaining = reachable[w];
      while (remaining != 0) {
        std::uint32_t category =
          static_cast<std::uint32_t>(std::countr_zero(remaining)) +
          64u * static_cast<std::uint32_t>(w);
        if (((pattern[bit >> 6] >> (bit & 63u)) & 1u) != 0)
          maskSetBit(directions, category);
        remaining &= remaining - 1;
        ++bit;
      }
    }
  }

  /// The tree is non-const because a pooled categorical draw allocates its
  /// mask in the tree's pool; the caller truncates back on rejection.
  Rule drawRuleForVariable(Tree& tree, const ColumnStore& data,
                           ext_rng* rng, int32_t nodeIndex,
                           int32_t variableIndex) const {
    Rule result;
    result.variableIndex = variableIndex;

    if (data.splitsBySubset(static_cast<size_t>(variableIndex))) {
      tree.withReachableMask(
        data, nodeIndex, variableIndex, reachableScratch_, nullptr,
        [&](const std::uint64_t* reachable, size_t numWords) {
          size_t numReachable = maskPopcount(reachable, numWords);
          patternScratch_.resize(numWords);
          drawCategoryPatternWide(rng, numReachable, patternScratch_.data(),
                                  numWords);
          size_t offset = tree.allocateMask(numWords);
          categoryDirectionsForPatternWide(reachable, patternScratch_.data(),
                                           tree.mutableMaskWordsFor(offset),
                                           numWords);
          result.setMaskOffset(offset);
        },
        [&](std::uint64_t reachable) {
          int numReachable = std::popcount(reachable);
          std::uint64_t pattern = drawCategoryPattern(rng, numReachable);
          result.setCategoryDirections(
            categoryDirectionsForPattern(reachable, pattern));
        });
      return result;
    }

    int32_t left, right;
    tree.splitInterval(data, nodeIndex, variableIndex, &left, &right);
    result.setSplitIndex(drawCutPosition(data, rng, variableIndex, left, right));
    // the missing direction is part of the rule, a symmetric coin drawn
    // only when the column can route a missing value - NA-free data spends
    // no extra generator draws
    if (data.hasMissing[static_cast<size_t>(variableIndex)])
      result.setMissingGoesRight(ext_rng_simulateBernoulli(rng, 0.5) == 1);
    return result;
  }

  Rule drawRuleAndVariable(Tree& tree, const ColumnStore& data,
                           ext_rng* rng, int32_t nodeIndex) const {
    int32_t variableIndex = drawSplitVariable(tree, data, rng, nodeIndex);
    assert(variableIndex != invalidVariable);
    return drawRuleForVariable(tree, data, rng, nodeIndex, variableIndex);
  }

private:
  /// growth() of a node that can split, read from a table of the first depths.
  /// The table names the base and power it was formed under and is formed again
  /// under any others, so whoever sets them need not say so.
  Growth growthAtDepth(std::size_t depth) const {
    const auto formed = [&](std::size_t d) {
      const double p = base / std::pow(1.0 + static_cast<double>(d), power);
      return Growth{p, std::log(p), std::log(1.0 - p)};
    };
    if (depth >= growthTable_.size()) return formed(depth);
    if (!(growthBase_ == base && growthPower_ == power)) {
      for (std::size_t d = 0; d < growthTable_.size(); ++d)
        growthTable_[d] = formed(d);
      growthBase_ = base;
      growthPower_ = power;
    }
    return growthTable_[depth];
  }
  mutable std::array<Growth, 16> growthTable_{};
  mutable double growthBase_ = std::numeric_limits<double>::quiet_NaN();
  mutable double growthPower_ = std::numeric_limits<double>::quiet_NaN();

  /// The open columns that can still split at a node, as the open columns less
  /// those its ancestors used up.
  struct OpenAt {
    /// The deepest node whose ancestors are asked: past it, as where the open
    /// columns are not known, count() is 0 and the walk over every column
    /// answers.
    static constexpr std::size_t maxDepth = 16;

    const std::vector<int32_t>& columns;
    std::size_t numUsedUp;
    std::array<std::size_t, maxDepth> usedUp;  // places in columns, ascending

    std::size_t count() const {
      return numUsedUp > maxDepth ? 0 : columns.size() - numUsedUp;
    }
    /// The k-th of them, ascending.
    int32_t column(std::size_t k) const {
      for (std::size_t u = 0; u < numUsedUp && usedUp[u] <= k; ++u) ++k;
      return columns[k];
    }
  };

  OpenAt openAt(const Tree& tree, const ColumnStore& data,
                int32_t nodeIndex) const {
    OpenAt open{openColumns_, 0, {}};
    if (!openColumns_.empty())
      open.numUsedUp = tree.usedUpColumns(data, nodeIndex, openColumns_,
                                          open.usedUp.data(), OpenAt::maxDepth);
    assert(open.count() == 0 || isWhatTheWalkFinds(open, tree, data, nodeIndex));
    return open;
  }

#ifndef NDEBUG
  /// Whether the walk over every column finds the same columns at the node:
  /// open columns a setter has outrun fail here.
  bool isWhatTheWalkFinds(const OpenAt& open, const Tree& tree,
                          const ColumnStore& data, int32_t nodeIndex) const {
    availableScratch_.resize(data.numPredictors);
    if (tree.collectAvailableVariables(data, nodeIndex,
                                       availableScratch_.data()) !=
        open.count())
      return false;
    for (std::size_t k = 0; k < open.count(); ++k)
      if (availableScratch_[static_cast<std::size_t>(open.column(k))] == 0)
        return false;
    return true;
  }
#endif

  /// The columns that can split at the root of any tree of the forest,
  /// ascending; empty where they are not known, and every query then walks the
  /// tree. Written by OpenColumnsScope alone, for as long as neither the
  /// columns nor the trees' restrictions can change.
  std::vector<int32_t> openColumns_;

  friend class OpenColumnsScope;
};

/// Tells a forest's prior, while it stands, which columns can split at the root
/// of any of the forest's trees. To be made where a run of moves starts and to
/// go before anything can change a column's cuts or categories or a tree's
/// restrictions. The columns stay unknown to the prior where the trees'
/// restrictions differ or one is an interaction constraint.
class OpenColumnsScope {
public:
  OpenColumnsScope(CGMTreePrior& prior, const std::vector<Tree>& trees,
                   const ColumnStore& data)
    // the object stands from here on, so a failure below clears the columns
    : OpenColumnsScope(prior) {
    for (const Tree& tree : trees)
      if (!tree.sharesColumns(trees[0])) return;
    if (trees.empty()) return;
    for (std::size_t j = 0; j < data.numPredictors; ++j)
      if (trees[0].variableAvailable(data, 0, static_cast<int32_t>(j)))
        openColumns_.push_back(static_cast<int32_t>(j));
  }
  ~OpenColumnsScope() { openColumns_.clear(); }
  OpenColumnsScope(const OpenColumnsScope&) = delete;
  OpenColumnsScope& operator=(const OpenColumnsScope&) = delete;

private:
  explicit OpenColumnsScope(CGMTreePrior& prior)
    : openColumns_(prior.openColumns_) {
    assert(openColumns_.empty());
  }

  std::vector<int32_t>& openColumns_;
};

/// Stabilized-softmax draw over a grid of log-weights: normalize by the log-
/// sum-exp (subtract the max, exponentiate, sum, divide), then draw a discrete
/// index. `logWeights` is overwritten in place with the normalized
/// probabilities. Shared by the grid full conditionals (DartPrior's alpha,
/// ResidualDfPrior's nu, NBShapePrior's r), each of which fills the array
/// with its own log-posterior first.
inline std::size_t drawFromLogWeights(ext_rng* rng, double* logWeights,
                                      std::size_t n) {
  double maxLog = -HUGE_VAL;
  for (std::size_t k = 0; k < n; ++k)
    if (logWeights[k] > maxLog) maxLog = logWeights[k];
  double total = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    logWeights[k] = std::exp(logWeights[k] - maxLog);
    total += logWeights[k];
  }
  for (std::size_t k = 0; k < n; ++k) logWeights[k] /= total;
  return ext_rng_drawFromDiscreteDistribution(rng, logWeights, n);
}

/// DART (Linero 2018): Dirichlet prior over split-variable probabilities.
/// s | counts ~ Dirichlet(alpha/p + m_1, ..., alpha/p + m_p), sampled via
/// normalized gammas. The concentration alpha is optionally sampled on a
/// fixed grid of lambda = alpha / (alpha + rho) with lambda ~ Beta(a, b);
/// all lgamma terms of the grid are precomputed, so the per-iteration alpha
/// update is O(gridSize) multiply-adds. Under a column mask the Dirichlet is
/// laid over the allowed columns alone - p is their count, in the default rho
/// as well - and every other column's probability is 0, so a restricted
/// forest draws what DART on the allowed columns draws.
struct DartPrior {
  double alpha = 1.0;
  bool updateAlpha = true;
  double betaA = 0.5, betaB = 1.0, rho = 0.0;  // rho <= 0 means numPredictors
  // Iterations to hold s uniform before updates begin, so the forest is
  // likelihood-informed when counts first enter the Dirichlet; starting cold
  // can lock s away from the signal variables. The BART package convention
  // is half of burn-in.
  std::size_t updateDelay = 0;
  std::vector<double> probabilities;

  /// columnMask, when non-null, is a 0/1 byte per predictor (1 = splittable)
  /// with at least one column allowed; it is copied.
  void initialize(std::size_t numPredictors,
                  const std::uint8_t* columnMask = nullptr) {
    numAllowed_ = numPredictors;
    if (columnMask != nullptr) {
      columnMask_.assign(columnMask, columnMask + numPredictors);
      numAllowed_ = 0;
      for (std::size_t j = 0; j < numPredictors; ++j)
        numAllowed_ += columnMask[j] != 0 ? 1 : 0;
    }
    double p = static_cast<double>(numAllowed_);
    probabilities.assign(numPredictors, 1.0 / p);
    for (std::size_t j = 0; j < columnMask_.size(); ++j)
      if (columnMask_[j] == 0) probabilities[j] = 0.0;
    buildGrid();
  }

  /// Takes \p stated's a, b, rho, update delay and whether alpha is drawn,
  /// and rebuilds the concentration grid. The split weights, the count of
  /// updates skipped and alpha are kept; alpha is the caller's. Requires
  /// initialize.
  void reconfigure(const DartPrior& stated) {
    betaA = stated.betaA;
    betaB = stated.betaB;
    rho = stated.rho;
    updateAlpha = stated.updateAlpha;
    updateDelay = stated.updateDelay;
    buildGrid();
  }

  void update(ext_rng* rng, const std::uint32_t* splitCounts) {
    if (numUpdatesSkipped_ < updateDelay) {
      ++numUpdatesSkipped_;
      return;
    }

    std::size_t numPredictors = probabilities.size();
    double p = static_cast<double>(numAllowed_);
    const bool masked = !columnMask_.empty();

    // an excluded column takes no draw, and is zeroed rather than skipped: an
    // installed state may carry a probability there
    double total = 0.0;
    for (std::size_t j = 0; j < numPredictors; ++j) {
      if (masked && columnMask_[j] == 0) {
        probabilities[j] = 0.0;
        continue;
      }
      double draw = ext_rng_simulateGamma(
        rng, alpha / p + static_cast<double>(splitCounts[j]), 1.0);
      probabilities[j] = draw > 1.0e-300 ? draw : 1.0e-300;
      total += probabilities[j];
    }
    for (std::size_t j = 0; j < numPredictors; ++j) probabilities[j] /= total;

    if (!updateAlpha) return;

    double sumLogProbabilities = 0.0;
    for (std::size_t j = 0; j < numPredictors; ++j)
      if (!masked || columnMask_[j] != 0)
        sumLogProbabilities += std::log(probabilities[j]);

    for (std::size_t k = 0; k < gridSize; ++k)
      gridWeight_[k] = gridConstant_[k] + (gridAlpha_[k] / p) * sumLogProbabilities;
    alpha = gridAlpha_[drawFromLogWeights(rng, gridWeight_.data(), gridSize)];
  }

  /// Replaces alpha, where it is drawn, and the split weights with a draw
  /// from their stated prior: alpha from the grid's prior weights alone, the
  /// Beta(a, b) kernel on lambda, then the weights from Dirichlet(alpha / p)
  /// over the allowed columns, every other column 0, as update draws them at
  /// zero counts. The count of updates skipped is left alone. Requires
  /// initialize.
  void drawFromPrior(ext_rng* rng) {
    if (updateAlpha) {
      std::copy(gridLogPrior_.begin(), gridLogPrior_.end(),
                gridWeight_.begin());
      alpha = gridAlpha_[drawFromLogWeights(rng, gridWeight_.data(), gridSize)];
    }

    std::size_t numPredictors = probabilities.size();
    double p = static_cast<double>(numAllowed_);
    const bool masked = !columnMask_.empty();
    double total = 0.0;
    for (std::size_t j = 0; j < numPredictors; ++j) {
      if (masked && columnMask_[j] == 0) {
        probabilities[j] = 0.0;
        continue;
      }
      double draw = ext_rng_simulateGamma(rng, alpha / p, 1.0);
      probabilities[j] = draw > 1.0e-300 ? draw : 1.0e-300;
      total += probabilities[j];
    }
    for (std::size_t j = 0; j < numPredictors; ++j) probabilities[j] /= total;
  }

  static constexpr std::size_t gridSize = 1000;

  // State serialization: the delay counter is the only hidden mutable state
  // (alpha and probabilities are public members).
  std::size_t numUpdatesSkipped() const { return numUpdatesSkipped_; }
  void setNumUpdatesSkipped(std::size_t value) { numUpdatesSkipped_ = value; }

private:
  /// Resolves rho <= 0 to the allowed column count and, where alpha is
  /// drawn, fills the grid's alphas, log-prior constants and prior weights.
  /// gridConstant_ carries the Dirichlet normalizer with the Beta kernel and
  /// is what update reads; gridLogPrior_ is the Beta kernel alone, which
  /// drawFromPrior reads. Each is its own expression, so update's constants
  /// do not depend on the second.
  void buildGrid() {
    double p = static_cast<double>(numAllowed_);
    if (rho <= 0.0) rho = p;
    if (!updateAlpha) return;
    gridAlpha_.resize(gridSize);
    gridConstant_.resize(gridSize);
    gridLogPrior_.resize(gridSize);
    gridWeight_.resize(gridSize);
    for (std::size_t k = 0; k < gridSize; ++k) {
      double lambda = static_cast<double>(k + 1) / static_cast<double>(gridSize + 1);
      double alphaK = lambda * rho / (1.0 - lambda);
      gridAlpha_[k] = alphaK;
      gridConstant_[k] = misc_logGamma(alphaK) - p * misc_logGamma(alphaK / p) +
                         (betaA - 1.0) * std::log(lambda) +
                         (betaB - 1.0) * std::log(1.0 - lambda);
      gridLogPrior_[k] = (betaA - 1.0) * std::log(lambda) +
                         (betaB - 1.0) * std::log(1.0 - lambda);
    }
  }

  std::vector<double> gridAlpha_, gridConstant_, gridLogPrior_, gridWeight_;
  // the columns the Dirichlet is laid over (empty = every column) and their
  // count
  std::vector<std::uint8_t> columnMask_;
  std::size_t numAllowed_ = 0;
  std::size_t numUpdatesSkipped_ = 0;
};

/// Chi hyperprior on the end-node precision parameter k. Since k ~ chi(nu)
/// gives k^2 ~ Gamma(nu/2, 1/2), the posterior of k^2 is gamma with shape
/// 0.5 (M + nu); a finite prior scale adds 0.5 / scale^2 to the rate. The
/// draw is exact and uncapped: under an infinite scale the posterior is
/// improper, and with little signal k can reach infinity, where the leaf
/// models pin every leaf at zero and k's conditional has no finite draw
/// (update). An infinite df puts all of the prior's mass, and so the
/// posterior's, at an infinite k.
struct ChiKHyperprior {
  double degreesOfFreedom = 1.5;
  double scale = HUGE_VAL;  // infinite = flat in the rate term

  /// The median of the chi variable the prior scales.
  double medianOfChi() const {
    return std::sqrt(ext_quantileOfChiSquared(0.5, degreesOfFreedom));
  }

  /// The prior's median k: infinite under the flat prior.
  double median() const { return scale * medianOfChi(); }

  /// A draw of k from k^2 ~ Gamma(shape, rate) with shape 0.5 (M + nu) and
  /// rate A + B, A = 0.5 SS / leafScale^2 and B = 0.5 / scale^2 (0 under an
  /// infinite scale), for \p sumSquaredParams SS over \p totalNumLeaves M.
  /// Evaluated directly, k = sqrt(X / rate) with X the gamma draw at unit
  /// rate, under an infinite scale and wherever the gamma scale 1 / rate is
  /// at most 2^512: k^2 then stays below DBL_MAX for any shape below 2^511.
  /// Above it under a finite scale, rescaledDraw, and under any scale where
  /// the rate overflows, by leaves far out or a scale near 0: a k of 0 there
  /// would leave the leaves no prior and never be drawn away from.
  double draw(ext_rng* rng, double sumSquaredParams, double totalNumLeaves,
              double leafScale) const {
    double shape = 0.5 * (totalNumLeaves + degreesOfFreedom);
    // classic form: numTrees * s_sq / nodeScale^2 == s_sq / leafScale^2
    double rate = 0.5 * sumSquaredParams / (leafScale * leafScale);
    bool finiteScale = std::fabs(scale) <= DBL_MAX;
    if (finiteScale) rate += 0.5 / (scale * scale);
    // an infinite shape (df) is refused by the gamma draw with a NaN; the
    // draw's limit is an infinite k
    if (!(shape <= DBL_MAX)) return HUGE_VAL;
    double gammaScale = 1.0 / rate;
    if (rate > DBL_MAX || (finiteScale && gammaScale > 0x1p512))
      return rescaledDraw(rng, shape, sumSquaredParams, leafScale);
    // under an infinite scale a rate below 1 / DBL_MAX, leaving the gamma
    // scale infinite, is refused by the gamma draw with a NaN; the draw's
    // limit is an infinite k
    if (!(gammaScale <= DBL_MAX)) return HUGE_VAL;
    return std::sqrt(ext_rng_simulateGamma(rng, shape, gammaScale));
  }

  /// Whether k's full conditional has no finite draw at \p sumSquaredParams:
  /// under an infinite scale with every leaf at zero the gamma rate is zero.
  /// update keeps k there, and a chain whose leaves were counted reads it as
  /// k having diverged.
  bool hasNoFiniteDraw(double sumSquaredParams) const {
    return sumSquaredParams == 0.0 && !(std::fabs(scale) <= DBL_MAX);
  }

  /// The k a sweep leaves, from the current \p k and the leaves' statistics:
  /// a draw from k's full conditional (draw) wherever that is proper,
  /// whatever \p k is, and \p k unchanged where it has no finite draw
  /// (hasNoFiniteDraw), consuming no variate, so a chain at k = Inf there
  /// stays at infinity. A finite scale makes the conditional proper at any
  /// sum of squares, zero included, so a k at infinity moves off on the next
  /// sweep (to +Inf again only where the draw itself passes DBL_MAX, as it can
  /// under a scale within a small factor of it). \p sumSquaredParams is a
  /// number: the sweep's check stops a chain whose statistic is not finite
  /// before k is drawn.
  double update(ext_rng* rng, double k, double sumSquaredParams,
                double totalNumLeaves, double leafScale) const {
    assert(!std::isnan(sumSquaredParams));
    if (hasNoFiniteDraw(sumSquaredParams)) return k;
    return draw(rng, sumSquaredParams, totalNumLeaves, leafScale);
  }

  /// The log density of v = log r where a move takes \p k to k e^-v and M
  /// leaves to e^v times theirs, without the likelihood's part and up to a
  /// constant: -nu v - (k e^-v / s)^2 / 2, the leaf prior's and the k prior's
  /// densities times the Jacobian r^(M - 1). k / s is divided by e^v before it
  /// is squared, so that a small k, whose own square is 0, still ends the
  /// density where k e^-v comes to s; without that the conditional is improper.
  double logDensityOfRescale(double k, double v) const {
    const double standardizedK = k / scale / std::exp(v);
    return -degreesOfFreedom * v - 0.5 * standardizedK * standardizedK;
  }

private:
  /// The draw where the scale is finite and the gamma scale 1 / (A + B) exceeds
  /// 2^512, so that evaluated directly 1 / (A + B), k^2 or, past a scale of
  /// about 1.3e154, scale^2 can overflow and leave k at +Inf, and where A
  /// overflows, which would leave k at 0. For any integer
  /// j, k = 2^j sqrt(Y) with Y ~ Gamma(shape, rate 4^j (A + B)) has
  /// k^2 ~ Gamma(shape, rate A + B), the same conditional. Its two terms are
  /// formed already scaled, 4^j A = 0.5 (4^j SS) / leafScale^2 and
  /// 4^j B = 0.5 / (scale 2^-j)^2. j = e_s, the binary exponent of scale,
  /// puts 4^j B in (1/2, 2] (0 at any j under an infinite scale, whose A is
  /// then the overflowing one), and the largest j putting 4^j A below 2 puts it
  /// at 1/8 or more; the smaller of the two holds both terms below 2 and one
  /// at 1/8 or more, so Y's gamma scale lies in (1/4, 8] and no step
  /// overflows short of k itself passing DBL_MAX. Scaling by a power of two
  /// is exact in binary floating point, and the gamma draw's scale enters its
  /// result only as a factor, so wherever every step of the direct evaluation
  /// stays finite and normal this is the same k bit for bit.
  double rescaledDraw(ext_rng* rng, double shape, double sumSquaredParams,
                      double leafScale) const {
    int exponent = INT_MAX;
    if (std::fabs(scale) <= DBL_MAX)
      std::frexp(scale, &exponent);
    if (sumSquaredParams > 0.0) {
      int sumExponent, leafExponent;
      std::frexp(sumSquaredParams, &sumExponent);
      std::frexp(leafScale, &leafExponent);
      exponent = std::min(
        exponent, static_cast<int>(
                    std::floor(-0.5 * (sumExponent - 2 * leafExponent))));
    }
    double rate = 0.5 * std::ldexp(sumSquaredParams, 2 * exponent) /
                  (leafScale * leafScale);
    double reducedScale = std::ldexp(scale, -exponent);
    rate += 0.5 / (reducedScale * reducedScale);
    return std::ldexp(std::sqrt(ext_rng_simulateGamma(rng, shape, 1.0 / rate)),
                      exponent);
  }
};

/// A forest's k prior as a sweep reads it: whether k is drawn and the chi
/// prior's df and scale. Two are equal where both hold k fixed or both draw it
/// under the same df and scale.
struct KPriorInForce {
  bool drawn = false;
  double degreesOfFreedom = 0.0;
  double scale = 0.0;

  bool operator==(const KPriorInForce& other) const {
    return drawn == other.drawn &&
           (!drawn || (degreesOfFreedom == other.degreesOfFreedom &&
                       scale == other.scale));
  }
};

/// How many chains' k diverged in a sampler's last run (Chain::kDiverged), the
/// first of them, from 0, with the df of its k prior, and the sampler's k prior
/// revision, which moves whenever a run starts under a k prior other than the
/// last run's, so a caller that has reported one divergence can tell a later
/// one under another prior from a repeat. It owns nothing, so R's warnings may
/// jump past one.
struct KDivergenceReport {
  std::size_t numChains = 0;
  std::size_t firstChain = 0;
  double degreesOfFreedom = 0.0;
  std::size_t priorRevision = 0;
};

/// Conjugate chi-squared residual variance prior; scale arrives already
/// derived (qchisq(1 - quantile, df) / df, then multiplied by the initial
/// sigma^2 estimate at initialization).
struct ChiSquaredScalePrior {
  double degreesOfFreedom = 3.0;
  double scale = 1.0;

  /// rowCount is the number of observations the rows in the likelihood stand
  /// for: under precision weights the count of rows with weight > 0
  /// (== numObservations when unweighted), since zero-weight rows drop from
  /// the weighted SSR and every leaf conditional and must not inflate the
  /// posterior df either; under frequency weights the sum of the weights over
  /// those rows, real-valued.
  double drawSigmaSqFromPosterior(ext_rng* rng, const double* y,
                                  const double* totalFits, const double* weights,
                                  std::size_t numObservations,
                                  double rowCount) const {
    double sumOfSquaredResiduals = weights == nullptr
      ? misc_computeSumOfSquaredResiduals(y, numObservations, totalFits)
      : misc_computeWeightedSumOfSquaredResiduals(y, numObservations, weights,
                                                  totalFits);
    double posteriorDegreesOfFreedom = degreesOfFreedom + rowCount;
    double posteriorScale = degreesOfFreedom * scale + sumOfSquaredResiduals;
    return posteriorScale /
           ext_rng_simulateChiSquared(rng, posteriorDegreesOfFreedom);
  }
};

/// The leaf model in force, as a value. All four location-scale leaves carry
/// the one `scale` field the calibration surface writes, so the write is total
/// over them; what the reported prior sd MEANS is leaf-specific and only this
/// tag can say which.
enum class LeafModelKind { constant = 0, monotone = 1, linear = 2, gp = 3 };

/// A leaf model type's tag. A property of the type alone, so constexpr; the
/// numbering is the one dbarts.h's dbarts_leaf_model publishes.
template <typename L> constexpr LeafModelKind leafModelKindOf() {
  if constexpr (std::is_same_v<L, MonotoneConstantGaussianLeaf>)
    return LeafModelKind::monotone;
  else if constexpr (std::is_same_v<L, LinearGaussianLeaf>)
    return LeafModelKind::linear;
  else if constexpr (std::is_same_v<L, GPGaussianLeaf>)
    return LeafModelKind::gp;
  else
    return LeafModelKind::constant;
}

/// Whether each of \p values' \p n entries is finite and above zero: what a
/// block of precisions (Student-t scales, Polya-Gamma variates) must be. The
/// comparison is false for NaN.
inline bool allPositiveAndFinite(const double* values, std::size_t n) {
  for (std::size_t i = 0; i < n; ++i)
    if (!(values[i] > 0.0 && values[i] < HUGE_VAL)) return false;
  return true;
}

/// Response families the sampler can run; gaussian fits the response
/// directly, the binary families fit a latent working response, aft fits
/// log survival times (right-censored observations carry latent log-times),
/// nbinom fits non-negative counts via the Polya-Gamma augmentation
/// (NBResponse).
enum class ResponseFamily { gaussian, probit, logistic, aft, ordinal, nbinom };

/// The kinds of response a sampler can hold, one per class derived from
/// ResponseModel. A ResponseFamily is what a factory is asked for and the kind
/// is what it builds (responseKindFor). A new kind goes ahead of multinomial,
/// the last, which numResponseKinds counts by.
enum class ResponseKind : std::uint8_t {
  gaussian, studentT, probit, logistic, aft, ordinal, nbinom, multinomial
};
inline constexpr std::size_t numResponseKinds =
  static_cast<std::size_t>(ResponseKind::multinomial) + 1;

/// The transform a chain's numbers are stored in (ResponseModel::getScale):
/// none; the range of the response less its offset; or a count response's
/// log-mean shift.
enum class ResponseUnits : std::uint8_t { none, range, countShift };

/// The scale an amplitude coupling states its forests' sizes against: read
/// from the response, the sd of a link's error distribution, or not stated,
/// for a kind the coupling does not take.
enum class LatentScale : std::uint8_t {
  notStated, fromResponse, standardNormal, logisticDistribution
};

/// What ResponseModel::latents() holds, a draw per row: a truncated normal
/// response, or a precision, Polya-Gamma or Gamma. A multinomial response
/// holds none, its coupling owning the Polya-Gamma draws.
enum class Augmentation : std::uint8_t {
  none, truncatedNormal, polyaGamma, gammaMixture
};

/// What a row's weight means: nothing, the kind taking none; a precision or a
/// frequency, as WeightsReading has it; 0/1 membership; or a count of
/// identical rows.
enum class WeightsMeaning : std::uint8_t {
  none, precisionOrFrequency, membership, counts
};

/// The values a row's response can take. A categoryIndex counts from 1 and
/// categoryCounts are a row of the multinomial count matrix.
enum class ResponseSupport : std::uint8_t {
  real, binary, categoryIndex, count, categoryCounts
};

/// The default of a fact a row must state. Not constexpr, so a row that leaves
/// the fact out does not compile.
struct Unstated { template<class Fact> operator Fact() const; };

/// The fixed facts of one kind of response, the same for every sampler of the
/// kind. Each response class states its row once, as its member \c facts, and
/// responseFacts reads it by kind. A flag a row leaves out is false,
/// and every other fact must be stated.
struct ResponseFacts {
  ResponseKind kind = Unstated();
  /// A residual scale of its own, drawn or held; otherwise sigma is 1.
  bool hasResidualScale = false;
  /// workingWeights() carries no latent precision, so that a variance forest
  /// can use it.
  bool precisionChannelFree = false;
  /// A per-row event status (setSurvivalStatus).
  bool carriesCensoring = false;
  /// Binomial trials may be given beside the response (setBinomialCounts).
  bool takesTrials = false;
  /// The parameters beside the fit: Student-t's df, the negative binomial's
  /// shape and the ordinal cutpoints.
  bool carriesResidualDf = false;
  bool carriesShape = false;
  bool carriesOrdinalThresholds = false;
  /// Forests can be combined through amplitudes under it.
  bool admittedByAmplitudeCoupling = false;
  /// The running residual can be stored in single precision.
  bool admitsSinglePrecision = false;
  /// The rescaling step that moves the latents (scaleLatents).
  bool rescalesLatents = false;
  /// The rescaling move with the latents integrated out
  /// (logLikelihoodAtScaledFits).
  bool scoresScaledFits = false;
  /// Its rows read the forest and the offset only through their sum, with no
  /// latent rebuilt from them at an offset write
  /// (ChainView::drawSharedLevelShift).
  bool takesSharedLevelShift = false;
  ResponseUnits units = Unstated();
  LatentScale latentScale = Unstated();
  Augmentation latent = Unstated();
  WeightsMeaning weights = Unstated();
  ResponseSupport support = Unstated();
};

/// The kind a factory builds for \p family: a finite \p residualDf selects
/// Student-t errors under gaussian and is ignored under every other family.
/// Never multinomial, which has a factory of its own.
inline ResponseKind responseKindFor(ResponseFamily family, double residualDf) {
  switch (family) {
  case ResponseFamily::gaussian:
    return std::isfinite(residualDf) ? ResponseKind::studentT
                                     : ResponseKind::gaussian;
  case ResponseFamily::probit: return ResponseKind::probit;
  case ResponseFamily::logistic: return ResponseKind::logistic;
  case ResponseFamily::aft: return ResponseKind::aft;
  case ResponseFamily::ordinal: return ResponseKind::ordinal;
  case ResponseFamily::nbinom: return ResponseKind::nbinom;
  }
  return ResponseKind::gaussian;  // no enumerator arrives here
}

/// How a family with a residual scale reads a row's weight w: a precision, the
/// row one observation of noise variance sigma^2 / w, or a frequency, the row
/// w identical observations. The two differ only in how many observations the
/// residual scale is read from; fixed at creation.
enum class WeightsReading { precision, frequency };

/// The largest count any surface accepts, one bound for a negative-binomial
/// response, a logistic count weight, a fixed negative-binomial shape and a
/// multinomial row's trial total. A count of c can cost c Polya-Gamma draws per
/// row per sweep, so the time a sweep takes grows with it without limit; the
/// response's count histogram is also sized by its largest count, at 8 bytes
/// a unit. A drawn shape stays on NBShapePrior's grid, which stops far below
/// it.
inline constexpr double maximumCount = 1.0e6;

/// Thrown from inside a Polya-Gamma latent refresh whose cancel function
/// turned true, as CountCanceled is from inside an order count.
struct RefreshCanceled : std::exception {
  const char* what() const noexcept override {
    return "the latent refresh was interrupted";
  }
};

/// The run's cancel function as a Polya-Gamma refresh polls it: once every
/// pollDraws draws, about 3 to 8 ms of them, and through the run's own
/// throttle, so the host is asked no more often than between sweeps and a
/// worker chain reads only the run's cancel flag. It draws nothing and reads
/// no clock between polls, so a refresh that is not stopped takes exactly the
/// draws it would take without it. Null outside a run, where nothing is polled.
class RefreshPoll {
public:
  static constexpr long pollDraws = 1L << 16;

  void set(const std::function<bool()>* cancel) {
    cancel_ = cancel;
    untilPoll_ = pollDraws;
  }
  /// Counts \p draws unit draws' worth of work, at least one; true when a
  /// poll falls due and the run asked to stop.
  bool charge(long draws) {
    untilPoll_ -= draws;
    if (untilPoll_ > 0) return false;
    untilPoll_ = pollDraws;
    return cancel_ != nullptr && (*cancel_)();
  }
  /// Counts one unit draw.
  bool stop() { return charge(1); }

private:
  const std::function<bool()>* cancel_ = nullptr;
  long untilPoll_ = pollDraws;
};

/// Numerically stable log(1 + exp(x)): the logistic log-likelihood's building
/// block, guarding against overflow for large x.
inline double logOnePlusExp(double x) {
  return x > 0.0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x));
}

/// Which vector a re-derivation of the response transform is about to take.
enum class IncomingVector { response, offset };

/// Response models own the working response the backfitting engine sees and
/// any per-iteration latent refresh; concrete classes own their O(n) loops.
/// Response/offset pointers are borrowed: the caller keeps them alive.
class ResponseModel {
public:
  virtual ~ResponseModel() = default;

  /// The engine's working response; contents may change across iterations
  /// for latent-variable models.
  virtual double* workingResponse() = 0;

  /// Per-observation precisions the engine weights tree updates by: the
  /// fixed user weights for gaussian, the current Polya-Gamma draws for
  /// logistic, the 0/1 membership or null (unit weights) for probit.
  /// Refreshed alongside the working response.
  virtual const double* workingWeights() const = 0;

  /// The weight row i carries in the likelihood as the caller gave it, and 0
  /// for a row out of it: a weight of 0, or a row the active mask or the
  /// owner's membership leaves out. Never a latent precision, which a draw
  /// moves. Default: every row in at 1.
  virtual double caseWeight(std::size_t /* i */) const { return 1.0; }

  /// Called once per sweep, ahead of the trees and after the per-sweep hook,
  /// against the fits, sigma and family parameters the previous sweep or a
  /// setter left; called only for a family whose latents() is non-null. sigma
  /// is the chain's current residual sd on the internal scale (1 for the
  /// binary families), which the Student-t scales and the aft imputed times
  /// are drawn at.
  virtual void refreshLatents(ext_rng* rng, const double* totalFits,
                              double sigma) = 0;

  /// Residual standard deviation update; fixed-sigma models return sigma.
  virtual double drawSigma(ext_rng* rng, const double* totalFits,
                           double sigma) = 0;

  // Between-sample mutation (the embedded-Gibbs API). No setter draws: each
  // stores what it is given and rebuilds what is deterministic in it from the
  // latents in force, which the next sweep's refreshLatents draws before
  // anything reads them. sigmaInOut is the chain's current sigma on the
  // internal scale; models that rescale keep it fixed on the original scale
  // across the change. updateScale re-anchors the transform to the new
  // response, as setOffset does; false locks it.
  virtual void setResponse(const double* y, bool updateScale,
                           double* sigmaInOut) = 0;
  virtual void setOffset(const double* offset, bool updateScale,
                         double* sigmaInOut) = 0;

  /// Whole-data replacement, possibly changing the number of observations;
  /// the latents start as creation starts them, since rows may differ in
  /// number, except that a Polya-Gamma family keeps each row's latent, by
  /// position, where the number is unchanged, every row marked all the same.
  /// A drawn family parameter (the ordinal cutpoints, the Student-t df, the
  /// negative-binomial shape) is kept. Models that rescale
  /// keep sigmaInOut fixed on the original scale. \p trials, borrowed and one
  /// per new row, are a binomial response's new trials, the successes in
  /// \p y: the caller passes them exactly where the response holds trials
  /// (trials() is not null) and null everywhere else, and every other
  /// response ignores them. \p active, null for none, is the new rows' 0/1
  /// mask as a constructor takes it: the transform is derived over the rows
  /// it and the weights keep. It is read for that alone and does not stay in
  /// force: the replacement leaves no mask, and the owner installs the new
  /// rows' (setActiveRows).
  virtual void setData(const double* y, const double* offset,
                       const double* weights, const double* trials,
                       const double* active, std::size_t numObservations,
                       double* sigmaInOut) = 0;
  /// setData under the transform (min, max), in getScale's form, in place of
  /// one derived from the new data, so that no mask is read; sigmaInOut and
  /// the variance prior move only where the transform does. A family that
  /// carries no units has none to hold and takes setData.
  virtual void setDataInScale(const double* y, const double* offset,
                              const double* weights, const double* trials,
                              std::size_t numObservations, double* sigmaInOut,
                              double /*min*/, double /*max*/) {
    setData(y, offset, weights, trials, nullptr, numObservations, sigmaInOut);
  }

  /// Replace the case weights (borrowed). For a family whose weights are a
  /// precision this is a bare pointer swap: nothing rescales, and the weighted
  /// residuals enter the next iteration's node statistics and sigma draw. A
  /// family that states its working response or precisions against the
  /// weights - logistic, whose counts are the Polya-Gamma shape, and
  /// Student-t, whose composite carries them - rebuilds those from the latents
  /// in force. Default: a no-op (the host rejects earlier).
  virtual void setWeights(const double*) {}

  /// A binomial response's per-row trials, borrowed, the successes in y
  /// (LogisticResponse constructed with trials); null for every other one.
  virtual const double* trials() const { return nullptr; }

  /// Replace a binomial response's successes and trials (both borrowed, one
  /// per row, the successes whole and at most the trials): the latents stand
  /// and what is deterministic is rebuilt from them, and the next sweep draws
  /// against the new counts. False, replacing nothing, where the response
  /// holds no trials.
  virtual bool setBinomialCounts(const double*, const double*) {
    return false;
  }

  /// Install (or clear, at a null pointer) a per-observation 0/1 active-row
  /// mask: a_i = 0 says row i is not in the data set for this sampler this
  /// sweep. The family composes a into its own workingWeights() - keeping the
  /// user weight pointer, which the two setters hold independently - and skips
  /// the inactive rows' latent draws and family-level sums. The values are
  /// COPIED, so the caller's array is free the moment this returns. The host
  /// has already validated the values and normalized an all-ones mask to a
  /// null pointer.
  /// Every latent keeps its value, a row the mask switches back in included:
  /// the next sweep draws it before anything reads it.
  virtual void setActiveRows(const double* active) = 0;

  /// Makes the room a family needs once a mask or a weight of 0 leaves a row
  /// out, in every buffer it composes the two in or reads its scale through.
  /// After it neither setter allocates, whichever row is out, until the
  /// number of rows changes; before it either can fail with the mask in and
  /// the buffer it is served from not yet the length of the rows. Changes
  /// nothing the family serves.
  virtual void reserveRowsOut() = 0;

  /// Makes the room setResponse needs for \p y, after which it allocates
  /// nothing; changes nothing else.
  virtual void reserveResponse(const double* /*y*/) {}

  /// Replace the residual-variance prior: re-anchors to the supplied
  /// original-scale sigma estimate exactly as construction does, so a swap
  /// before any run matches creating with the new prior. A no-op for the
  /// fixed-sigma binary families.
  virtual void setSigmaPrior(double /*sigmaEstimate*/, double /*degreesOfFreedom*/,
                             double /*rawScale*/) {}

  /// Install (or clear, at a null pointer) the heteroscedastic variance
  /// surface s^2(x_i), length numObservations, on the WORKING scale and
  /// BORROWED: under a variance forest the scalar sigma is pinned at 1 and
  /// this vector carries the residual variance row by row, so a family that
  /// draws a latent or reports a density at the residual scale reads
  /// sqrt(s^2(x_i)) where it would read sigma. The host installs it at every
  /// allocation of the forest's combined-variance storage, so the pointer
  /// cannot go stale; the values move under it each sweep, which is the
  /// point. Default: ignore it, for a family that reads no residual scale.
  virtual void setVarianceSurface(const double* /*variance*/) {}

  /// Install a new per-observation right-censoring status, length
  /// numObservations: 1 an uncensored event, 0 a right-censored observation.
  /// The family rebuilds its censoring structure against the OBSERVED times in
  /// force - an observation leaving the censored set is restored to its own
  /// observed time, which is data rather than a draw - and the values are read
  /// here, not retained. Neither the latents nor the working response move:
  /// the host calls this BEFORE setResponse, whose rebuild then serves both
  /// changes at once. Default: ignore it, for a family that carries no
  /// censoring.
  virtual void setSurvivalStatus(const double* /*status*/) {}

  virtual const double* latents() const { return nullptr; }

  /// The per-row draw of a family whose latents are Polya-Gamma: its counts,
  /// method and test setting; null for every other family. A family that
  /// overrides it overrides polyaGammaShape() too.
  virtual PolyaGammaRows* polyaGammaRows() { return nullptr; }
  virtual const PolyaGammaRows* polyaGammaRows() const { return nullptr; }
  /// Row \p i's Polya-Gamma shape, asked only of a family whose
  /// polyaGammaRows() is not null: the default is never read. It is not pure,
  /// so the families without Polya-Gamma latents need not state it.
  virtual double polyaGammaShape(std::size_t /*i*/) const { return 0.0; }

  /// Whether \p latents, \p numObservations stored values, is a block this
  /// family can hold in latents(). True by default: a latent response is any
  /// real number. A family whose latents are precisions overrides it, since
  /// its sweep divides by them and draws against them. Asked of a state
  /// before it is installed; reads nothing of the model's own.
  virtual bool canHoldLatents(const double* /*latents*/,
                              std::size_t /*numObservations*/) const {
    return true;
  }

  /// The current training offset (borrowed), or null. Recorded training
  /// fits add it back, keeping them on the original scale.
  virtual const double* offset() const = 0;

  /// State restoration: overwrite the latent state with previously stored
  /// latents() values and rebuild the working response from them. A no-op
  /// for models without latents.
  virtual void restoreLatents(const double*) {}

  /// Multiply the active rows' latents by factor and rebuild the working
  /// response from them in place, so a pointer the sweep holds to it stays
  /// valid. Only a family whose latent is a location-scale draw with a unit
  /// residual scale can take it; every other family refuses with false.
  virtual bool scaleLatents(double /*factor*/) { return false; }

  /// State serialization of the response transform: gaussian's offset-
  /// adjusted (min, max), whose evolution under setOffset(updateScale) is
  /// otherwise unrecoverable from the data, and nbinom's log-mean shift c as
  /// (c, c + 1); scale-free families report (0, 0) and ignore restoration.
  /// A family that reports a transform reports an increasing pair, which is
  /// what the chain keys restoration on.
  virtual void getScale(double& min, double& max) const { min = max = 0.0; }
  virtual void restoreScale(double /*min*/, double /*max*/) {}

  /// Whether a re-derivation of the transform against \p values would find
  /// too little to read: a row is out of the likelihood and the rows in hold
  /// fewer than two distinct values of what the transform is derived from.
  /// \p values is the incoming response, read against the offset in force, or
  /// the incoming offset (null for none), read against the response in force.
  /// A row is in by membership - a positive user weight and no mask switching
  /// it off - whatever precision the family serves for it. False with every
  /// row in, and for a family that derives nothing from the response.
  virtual bool lacksDistinctRowsIn(IncomingVector, const double*) const {
    return false;
  }

  /// The rows the last derivation of the transform read, a nonzero byte per
  /// row read, or null where it read every row or the family records none.
  virtual const unsigned char* scaleRows() const { return nullptr; }

  /// The internal residual sd a chain starts at, and what carries a fit and a
  /// sigma back to the original response scale. The defaults are the unit
  /// scale of a latent-variable response, whose sigma is 1.
  virtual double initialSigma() const { return 1.0; }
  virtual double fitScale() const { return 1.0; }
  virtual double fitShift() const { return 0.0; }
  virtual double sigmaScale() const { return 1.0; }

  /// Per-observation log-likelihood of the training response under the
  /// current fit, into out (numObservations values). totalFits is the forest
  /// sum on the internal scale and sigma the internal residual sd; each family
  /// applies its own transform and density. The default NaN-fills, so a family
  /// without a defined channel reports "unavailable" rather than a wrong value.
  virtual void computeLogLikelihood(const double* /*totalFits*/,
                                    double /*sigma*/,
                                    std::size_t numObservations,
                                    double* out) const {
    for (std::size_t i = 0; i < numObservations; ++i)
      out[i] = std::numeric_limits<double>::quiet_NaN();
  }

  /// The log-likelihood of the training response along a forest's scale
  /// orbit: the sum, over the rows in the likelihood, of
  /// computeLogLikelihood's term at location
  /// factor * scaled[i] + unscaled[i] + offset_i, \p unscaled null where
  /// nothing is held beside the scaled fits. Neither the offset nor
  /// \p unscaled is scaled. A row is in unless a mask, a count of 0 or, on a
  /// binomial response, no trials leave it out. The sum is part of the draw
  /// of whatever reads it, so in the reference build and the component
  /// tests, where draws are compared bit for bit, it stays one scalar
  /// accumulation in row order; a shipped build may split it into banks or
  /// vectorize it. NaN for a family that defines none, which no caller
  /// reaches.
  virtual double logLikelihoodAtScaledFits(const double* /*scaled*/,
                                           const double* /*unscaled*/,
                                           double /*factor*/) const {
    return std::numeric_limits<double>::quiet_NaN();
  }

  /// Continuous responses under a Student-t error distribution (TResponse)
  /// carry a residual degrees of freedom nu beside the mixing precisions in
  /// latents(). drawsResidualDf says nu is drawn rather than held fixed, and
  /// gates the state's nu block.
  virtual bool drawsResidualDf() const { return false; }
  virtual double residualDf() const { return 0.0; }
  virtual void restoreResidualDf(double /*nu*/) {}
  /// Installs the df as a model change: \p residualDf > 0 holds nu there, a
  /// non-positive value draws it from the next sweep on, starting at the value
  /// in force. Does nothing off a family carrying one.
  virtual void installResidualDf(double /*residualDf*/) {}

  /// Ordinal (cumulative-probit) responses (OrdinalResponse) carry a length-
  /// (K-1) threshold vector the state block serializes as a by-name
  /// "thresholds" slot; other families carry none, so their states omit it and an ordinal
  /// sampler refuses a state lacking one. numOrdinalThresholds() is the block
  /// length, the residualDf trio's vector analog (a scalar needed no length).
  virtual const double* ordinalThresholds() const { return nullptr; }
  virtual std::size_t numOrdinalThresholds() const { return 0; }
  virtual void restoreOrdinalThresholds(const double* /*gamma*/) {}

  /// Count responses under a negative-binomial distribution (NBResponse) carry
  /// a scalar shape r. drawsShape says r is drawn rather than held fixed, and
  /// gates the state's by-name "shape" block (the residualDf scalar analog).
  /// The name is parameterization-neutral and the value real-valued (grid mode
  /// stores an integer-valued double), so a later real-r mode loads and saves
  /// with no state-format change. RESTORE CONTRACT: restoreShape MUST run
  /// before restoreLatents, which rebuilds the working response from omega
  /// AND r.
  virtual bool drawsShape() const { return false; }
  virtual double shape() const { return 0.0; }
  virtual void restoreShape(double /*r*/) {}
  /// Installs the shape as a model change: \p shape > 0, whole, holds r
  /// there, a non-positive value draws it from the next sweep on, starting at
  /// the value in force. Does nothing off a family carrying one.
  virtual void installShape(double /*shape*/) {}

  /// The run's cancel function, which the Polya-Gamma refreshes poll inside
  /// their draws and answer by throwing RefreshCanceled; null outside a run.
  void setRefreshCancel(const std::function<bool()>* cancel) {
    refreshPoll_.set(cancel);
  }

  /// \name Row marks
  /// A marked row is owed a fresh draw of its latent from its conditional
  /// before anything reads the latent. A family that holds latents sizes the
  /// marks wherever it starts them (resetRowMarks), every row marked; the
  /// gaussian family holds none, and every write below is a no-op there. The
  /// chain marks a row whenever its fit, offset, response, weight,
  /// membership, scale or the family's shape moves outside a sweep, and marks
  /// every row in a sweep whose forests do not all read the latents at the
  /// precision they were drawn as (Chain::composeForestWeights). The
  /// family clears a row's mark only once refreshLatents has drawn that row
  /// from its conditional. A row the family does not so draw keeps its mark:
  /// one out of the likelihood, an uncensored aft row and a multinomial row,
  /// whose precisions its coupling draws, and a row whose draw was a close
  /// call, which kept its latent. A refresh stopped part way leaves every row
  /// it had not reached marked, and one that puts every latent back puts the
  /// marks back with them. A state records the marks only where a draw can read
  /// them (Chain::getState). The Polya-Gamma families read them: a marked
  /// row is never drawn by the accept-or-keep step (PolyaGammaRows). Any
  /// write that marks a row also raises marksSet(), which the chain clears
  /// after each sweep's augmentation draw, so a raised flag at the next
  /// sweep's start says a change reached the rows between the two.
  /// @{
  void markRow(std::size_t i) noexcept {
    if (rowMarks_.empty()) return;
    assert(i < rowMarks_.size());
    rowMarks_[i] = 1;
    marksSet_ = true;
  }
  void markEveryRow() noexcept {
    if (rowMarks_.empty()) return;
    std::fill(rowMarks_.begin(), rowMarks_.end(), std::uint8_t{1});
    marksSet_ = true;
  }
  /// Whether a row has been marked since the last clearMarksSet(): the chain
  /// reads it to tell a change made between sweeps.
  bool marksSet() const noexcept { return marksSet_; }
  void clearMarksSet() noexcept { marksSet_ = false; }
  /// A byte per row, nonzero where the row is marked, empty where the family
  /// holds no marks: what a refresh that may put every latent back keeps
  /// beside them.
  const std::vector<std::uint8_t>& rowMarks() const noexcept {
    return rowMarks_;
  }
  /// Puts back marks rowMarks() returned for the rows in force.
  void restoreRowMarks(const std::vector<std::uint8_t>& marks) noexcept {
    assert(marks.size() == rowMarks_.size());
    std::copy(marks.begin(), marks.end(), rowMarks_.begin());
  }
  /// Whether a draw of the latents can read a mark: whether some row, in or out
  /// of the likelihood, has a shape the accept-or-keep step can take.
  bool latentsCanStep() const {
    const PolyaGammaRows* rows = polyaGammaRows();
    if (rows == nullptr) return false;
    for (std::size_t i = 0; i < rowMarks_.size(); ++i)
      if (rows->canStep(polyaGammaShape(i))) return true;
    return false;
  }
  /// The marked rows in order, as a state records them.
  std::vector<std::size_t> markedRows() const {
    std::vector<std::size_t> rows;
    for (std::size_t i = 0; i < rowMarks_.size(); ++i)
      if (rowMarks_[i] != 0) rows.push_back(i);
    return rows;
  }
  /// Leaves marked exactly \p rows, markedRows() of the response whose latents
  /// this one now holds, with marksSet() lowered: no change is made to them.
  void restoreMarkedRows(const std::vector<std::size_t>& rows) noexcept {
    std::fill(rowMarks_.begin(), rowMarks_.end(), std::uint8_t{0});
    for (std::size_t i : rows) {
      assert(i < rowMarks_.size());
      rowMarks_[i] = 1;
    }
    marksSet_ = false;
  }
  /// @}

protected:
  /// Sizes the marks to a new set of \p numObservations rows, every one
  /// marked; a family that holds latents calls it wherever it starts them.
  void resetRowMarks(std::size_t numObservations) {
    rowMarks_.assign(numObservations, std::uint8_t{1});
    marksSet_ = true;
  }
  /// Whether row \p i is marked, in a family that holds latents.
  bool rowIsMarked(std::size_t i) const noexcept {
    assert(i < rowMarks_.size());
    return rowMarks_[i] != 0;
  }
  /// Row \p i's latent has just been drawn from its conditional.
  void clearRowMark(std::size_t i) noexcept {
    assert(i < rowMarks_.size());
    rowMarks_[i] = 0;
  }

  RefreshPoll refreshPoll_;

private:
  std::vector<std::uint8_t> rowMarks_;
  bool marksSet_ = false;
};

class GaussianResponse final : public ResponseModel {
public:
  static constexpr ResponseFacts facts{
    .kind = ResponseKind::gaussian,
    .hasResidualScale = true,
    .precisionChannelFree = true,
    .admittedByAmplitudeCoupling = true,
    .admitsSinglePrecision = true,
    .takesSharedLevelShift = true,
    .units = ResponseUnits::range,
    .latentScale = LatentScale::fromResponse,
    .latent = Augmentation::none,
    .weights = WeightsMeaning::precisionOrFrequency,
    .support = ResponseSupport::real};

  /// sigmaRawScale is qchisq(1 - quantile, df) / df; offset may be null.
  /// Under \p reading frequency the weights are also the rows' counts, until
  /// an owner names others (setCounts). \p active is the 0/1 mask in force
  /// from the start, copied, null for none: the range, and sigma's start and
  /// prior on it, are read over the rows it keeps, as over those of positive
  /// weight.
  GaussianResponse(const double* y, const double* offset, const double* weights,
                   std::size_t numObservations, double sigmaEstimate,
                   double sigmaDf, double sigmaRawScale,
                   WeightsReading reading = WeightsReading::precision,
                   const double* active = nullptr)
    : y_(y), offset_(offset), weights_(weights), userWeights_(weights),
      counts_(reading == WeightsReading::frequency ? weights : nullptr),
      numObservations_(numObservations), reading_(reading) {
    installMask(active);
    yRescaled_.resize(numObservations);
    rescale();

    initialSigma_ = sigmaEstimate / range_;
    sigmaSqPrior_.degreesOfFreedom = sigmaDf;
    sigmaSqPrior_.scale = initialSigma_ * initialSigma_ * sigmaRawScale;
  }

  double* workingResponse() override { return yRescaled_.data(); }
  const double* workingWeights() const override { return weights_; }
  double caseWeight(std::size_t i) const override {
    if (!isRowIn(i)) return 0.0;
    return userWeights_ != nullptr ? userWeights_[i] : 1.0;
  }
  const double* offset() const override { return offset_; }
  void refreshLatents(ext_rng*, const double*, double) override {}

  double drawSigma(ext_rng* rng, const double* totalFits, double) override {
    return std::sqrt(sigmaSqPrior_.drawSigmaSqFromPosterior(
      rng, yRescaled_.data(), totalFits, weights_, numObservations_,
      rowCount_));
  }

  void setResponse(const double* y, bool updateScale,
                   double* sigmaInOut) override {
    if (updateScale) {
      // sigma and the variance prior stay fixed on the original scale
      double sigmaUnscaled = *sigmaInOut * range_;
      double priorUnscaled = sigmaSqPrior_.scale * range_ * range_;

      y_ = y;
      rescale();

      sigmaSqPrior_.scale = priorUnscaled / (range_ * range_);
      *sigmaInOut = sigmaUnscaled / range_;
    } else {
      // reuse the existing data scale
      y_ = y;
      std::memcpy(yRescaled_.data(), y_, numObservations_ * sizeof(double));
      if (offset_ != nullptr)
        misc_subtractVectorsInPlace(offset_, numObservations_, yRescaled_.data());
      misc_addScalarToVectorInPlace(yRescaled_.data(), numObservations_, -low_);
      misc_scalarMultiplyVectorInPlace(yRescaled_.data(), numObservations_,
                                       1.0 / range_);
      misc_addScalarToVectorInPlace(yRescaled_.data(), numObservations_, -0.5);
    }
  }

  void setData(const double* y, const double* offset, const double* weights,
               const double*, const double* active,
               std::size_t numObservations, double* sigmaInOut) override {
    replaceData(y, offset, weights, active, numObservations, sigmaInOut,
                nullptr);
  }
  void setDataInScale(const double* y, const double* offset,
                      const double* weights, const double*,
                      std::size_t numObservations, double* sigmaInOut,
                      double min, double max) override {
    double held[2] = {min, max};
    replaceData(y, offset, weights, nullptr, numObservations, sigmaInOut,
                held);
  }

  /// The two setters are absolute and independent: this replaces the borrowed
  /// user weights and recomposes against whatever mask is installed, so the
  /// served precisions are w * a in either call order. Under frequency the
  /// weights are the counts too, unless an owner names the counts.
  void setWeights(const double* weights) override {
    userWeights_ = weights;
    if (reading_ == WeightsReading::frequency && !countsOwned_)
      counts_ = weights;
    recomposeActiveRows();
  }

  /// Names the rows' counts under frequency, borrowed, for an owner that
  /// serves this model precisions which are not the counts (Student-t's
  /// mixture composite); null counts every row in once. Read from the next
  /// install of the precisions (setWeights, setData), which the owner makes
  /// after naming them, as it does after a change of its membership. Ignored
  /// under precision.
  void setCounts(const double* counts) {
    if (reading_ != WeightsReading::frequency) return;
    countsOwned_ = true;
    counts_ = counts;
  }

  WeightsReading weightsReading() const { return reading_; }

  /// a_i multiplies the case weight, so a masked gaussian is exactly
  /// setWeights(w * a) - including the sigma posterior's degrees of freedom,
  /// which installWeights RECOUNTS off the composite rather than leaving at
  /// the unmasked total, under either reading.
  void setActiveRows(const double* active) override {
    if (active == nullptr && activeRows_.empty()) return;
    installMask(active);
  }
  void reserveRowsOut() override {
    activeRows_.reserve(numObservations_);
    composite_.reserve(numObservations_);
    scaleRows_.reserve(numObservations_);
  }

  void setSigmaPrior(double sigmaEstimate, double degreesOfFreedom,
                     double rawScale) override {
    double sigmaInternal = sigmaEstimate / range_;
    sigmaSqPrior_.degreesOfFreedom = degreesOfFreedom;
    sigmaSqPrior_.scale = sigmaInternal * sigmaInternal * rawScale;
  }

  /// Only computeLogLikelihood reads it: the residual sd the density scores
  /// at. drawSigma is gated off by the host under a variance forest, and the
  /// working response the mean forest backfits against carries no scale.
  void setVarianceSurface(const double* variance) override {
    variance_ = variance;
  }

  void setOffset(const double* offset, bool updateScale,
                 double* sigmaInOut) override {
    setOffset(offset, updateScale, sigmaInOut, nullptr);
  }

  /// setOffset with the vector a re-derived range is read from named by the
  /// caller: rangeResponse has numObservations values and stands in for the
  /// response in the range alone, the working response still being built from
  /// the response itself. Null reads the response, and is the virtual above.
  /// Ignored when updateScale is false.
  void setOffset(const double* offset, bool updateScale, double* sigmaInOut,
                 const double* rangeResponse) {
    if (updateScale) {
      double sigmaUnscaled = *sigmaInOut * range_;
      double priorUnscaled = sigmaSqPrior_.scale * range_ * range_;

      offset_ = offset;
      rescale(rangeResponse);

      sigmaSqPrior_.scale = priorUnscaled / (range_ * range_);
      *sigmaInOut = sigmaUnscaled / range_;
    } else {
      // reuse the existing data scale
      offset_ = offset;
      std::memcpy(yRescaled_.data(), y_, numObservations_ * sizeof(double));
      if (offset_ != nullptr)
        misc_subtractVectorsInPlace(offset_, numObservations_, yRescaled_.data());
      misc_addScalarToVectorInPlace(yRescaled_.data(), numObservations_, -low_);
      misc_scalarMultiplyVectorInPlace(yRescaled_.data(), numObservations_,
                                       1.0 / range_);
      misc_addScalarToVectorInPlace(yRescaled_.data(), numObservations_, -0.5);
    }
  }

  double initialSigma() const override { return initialSigma_; }
  double fitScale() const override { return range_; }
  double fitShift() const override { return range_ * 0.5 + low_; }
  double sigmaScale() const override { return range_; }

  /// dnorm(y_i, mu_i, sigma_i) with mu the original-scale fit (fits carry any
  /// offset) and sigma_i the residual sd scaled by the precision weight:
  /// y | x ~ N(f(x) + offset, sigma^2 / w_i). Under frequency the row is w_i
  /// observations at the residual sd, so its entry is w_i times the one
  /// observation's log density. A row whose composed weight is zero is not
  /// in the model at all, so its entry is NaN - the channel's own
  /// "unavailable" flag - rather than the -Inf an infinite sd would give.
  ///
  /// Under a variance surface the scalar sigma is the pinned 1 and carries no
  /// residual scale, so the row's own sqrt(s^2(x_i)) supplies it; without one
  /// the expression is the literal scalar product, so a homoscedastic report
  /// is bit-for-bit what it was.
  void computeLogLikelihood(const double* totalFits, double sigma,
                            std::size_t numObservations,
                            double* out) const override {
    double shift = range_ * 0.5 + low_;
    double sigmaOriginal = sigma * range_;
    for (std::size_t i = 0; i < numObservations; ++i) {
      if (weights_ != nullptr && weights_[i] == 0.0) {
        out[i] = std::numeric_limits<double>::quiet_NaN();
        continue;
      }
      double mu = range_ * totalFits[i] + shift +
                  (offset_ != nullptr ? offset_[i] : 0.0);
      double residualSd = variance_ != nullptr
                            ? std::sqrt(variance_[i]) * range_
                            : sigmaOriginal;
      if (reading_ == WeightsReading::frequency) {
        double logDensity = ext_dnorm(y_[i], mu, residualSd, 1);
        out[i] = counts_ != nullptr ? counts_[i] * logDensity : logDensity;
        continue;
      }
      double sd = weights_ != nullptr ? residualSd / std::sqrt(weights_[i])
                                      : residualSd;
      out[i] = ext_dnorm(y_[i], mu, sd, 1);
    }
  }

  /// The recorded pair: a constant response's is (c, c), never the window
  /// c - 0.5 to c + 0.5 its transform runs on.
  void getScale(double& min, double& max) const override {
    min = min_;
    max = max_;
  }

  /// Installs a stored transform, rebuilding the working response under it
  /// and re-anchoring the variance prior on the original scale, exactly as
  /// the mutation methods do; the chain's internal sigma is restored from
  /// the same state afterwards, so no sigmaInOut here. A stored (c, c) is
  /// read as the window centered on c, as readRange sets it.
  void restoreScale(double min, double max) override {
    double priorUnscaled = sigmaSqPrior_.scale * range_ * range_;

    min_ = min;
    max_ = max;
    setWindow();

    std::memcpy(yRescaled_.data(), y_, numObservations_ * sizeof(double));
    if (offset_ != nullptr)
      misc_subtractVectorsInPlace(offset_, numObservations_,
                                  yRescaled_.data());
    misc_addScalarToVectorInPlace(yRescaled_.data(), numObservations_, -low_);
    misc_scalarMultiplyVectorInPlace(yRescaled_.data(), numObservations_,
                                     1.0 / range_);
    misc_addScalarToVectorInPlace(yRescaled_.data(), numObservations_, -0.5);

    sigmaSqPrior_.scale = priorUnscaled / (range_ * range_);
  }

  bool lacksDistinctRowsIn(IncomingVector which,
                           const double* values) const override {
    return which == IncomingVector::response ? rowsInLackRange(values, offset_)
                                             : rowsInLackRange(y_, values);
  }

  /// lacksDistinctRowsIn with both vectors named: \p source less \p offset
  /// (null for none). The answer rescale itself acts on.
  bool rowsInLackRange(const double* source, const double* offset) const {
    RowsInRange in = readRowsIn(source, offset);
    return in.anyOut && !(in.max > in.min);
  }
  const unsigned char* scaleRows() const override {
    return scaleRows_.empty() ? nullptr : scaleRows_.data();
  }
  /// Names the rows in the likelihood, a nonzero byte per row in, for an
  /// owner that serves this model precisions which are not its membership;
  /// null reads the weights and mask held here. Borrowed: the owner installs
  /// it again when the array moves.
  void setMembership(const unsigned char* membership) {
    membership_ = membership;
  }

private:
  friend struct TestPeer;

  /// The one write path to the served precisions: every install recounts the
  /// rows in, so the sigma posterior's df can never lag the weights or the
  /// mask.
  void installWeights(const double* weights) {
    weights_ = weights;
    rowCount_ = countRowsIn(weights);
  }

  /// The observations the rows in the likelihood stand for, served the
  /// precisions \p weights: under precision the positive ones, exactly as a
  /// count; under frequency the sum of the counts over the rows in, which the
  /// owner's membership names where it serves precisions that are not the
  /// counts.
  double countRowsIn(const double* weights) const {
    if (reading_ == WeightsReading::precision)
      return static_cast<double>(
        countPositiveWeights(weights, numObservations_));
    double total = 0.0;
    for (std::size_t i = 0; i < numObservations_; ++i) {
      bool in = membership_ != nullptr
                  ? membership_[i] != 0
                  : weights == nullptr || weights[i] > 0.0;
      if (in) total += counts_ != nullptr ? counts_[i] : 1.0;
    }
    return total;
  }

  /// Takes \p active, copied, or no mask where it is null, and serves the
  /// precisions under it.
  void installMask(const double* active) {
    copyOrClear(activeRows_, active, numObservations_);
    if (active != nullptr) composite_.resize(numObservations_);
    recomposeActiveRows();
  }

  /// c_i = w_i a_i, or the borrowed user pointer BY IDENTITY when no mask is
  /// installed - which is what keeps the fused node-average path reachable on
  /// an unmasked unweighted sampler.
  void recomposeActiveRows() {
    if (activeRows_.empty()) {
      installWeights(userWeights_);
      return;
    }
    for (std::size_t i = 0; i < numObservations_; ++i)
      composite_[i] =
        (userWeights_ != nullptr ? userWeights_[i] : 1.0) * activeRows_[i];
    installWeights(composite_.data());
  }

  /// Zero-weight rows are documented as ignored; the sigma posterior df counts
  /// only positive-weight rows (all n when unweighted).
  static std::size_t countPositiveWeights(const double* weights,
                                          std::size_t numObservations) {
    if (weights == nullptr) return numObservations;
    std::size_t count = 0;
    for (std::size_t i = 0; i < numObservations; ++i)
      if (weights[i] > 0.0) ++count;
    return count;
  }

  /// Writes source less the offset in force into the working buffer.
  void formOffsetAdjusted(const double* source) {
    if (offset_ != nullptr) {
      misc_subtractVectors(offset_, numObservations_, source,
                           yRescaled_.data());
    } else {
      std::memcpy(yRescaled_.data(), source, numObservations_ * sizeof(double));
    }
  }

  /// The range over every row: the minimum and maximum of the working
  /// buffer, which the caller has filled with the vector the range is read
  /// from, less the offset. A range of zero width is held at 1.
  void readRange() {
    min_ = yRescaled_[0];
    max_ = yRescaled_[0];
    for (std::size_t i = 1; i < numObservations_; ++i) {
      if (yRescaled_[i] < min_) min_ = yRescaled_[i];
      if (yRescaled_[i] > max_) max_ = yRescaled_[i];
    }
    setWindow();
  }

  /// The transform's window from the recorded (min_, max_): the range and its
  /// low end, min_ itself where the range is positive. A range of zero width
  /// is held at 1 and centered on the one value, its low end min_ - 0.5, so a
  /// constant response maps to 0 on the working scale and its fits are
  /// centered on it.
  void setWindow() {
    range_ = max_ - min_;
    low_ = min_;
    if (range_ == 0.0) {
      range_ = 1.0;
      low_ = min_ - 0.5;
    }
  }

  /// What readRowsIn found: the range over the rows in the likelihood, empty
  /// (max below min) where none is in, and whether a row is out of it.
  struct RowsInRange {
    double min = std::numeric_limits<double>::infinity(), max = -min;
    bool anyOut = false;
  };

  /// Whether row i is in the likelihood: as its owner names it, or by a
  /// positive user weight and a mask that keeps it. Never by the served
  /// precision, which a mixture scale can take to zero.
  bool isRowIn(std::size_t i) const {
    if (membership_ != nullptr) return membership_[i] != 0;
    return (userWeights_ == nullptr || userWeights_[i] > 0.0) &&
           (activeRows_.empty() || activeRows_[i] != 0.0);
  }

  /// The one read of the rows in: the unweighted range of \p source less
  /// \p offset (null for none) over them, and whether a row is out. With no
  /// weights, mask or membership no row can be out and none is read.
  RowsInRange readRowsIn(const double* source, const double* offset) const {
    RowsInRange in;
    if (membership_ == nullptr && userWeights_ == nullptr &&
        activeRows_.empty())
      return in;
    for (std::size_t i = 0; i < numObservations_; ++i) {
      if (!isRowIn(i)) {
        in.anyOut = true;
        continue;
      }
      double value = offset != nullptr ? source[i] - offset[i] : source[i];
      if (value < in.min) in.min = value;
      if (value > in.max) in.max = value;
    }
    return in;
  }

  /// setData's body: the transform derived where \p held is null, over the
  /// rows \p weights and \p active keep, by the read the constructor makes;
  /// and otherwise the recorded pair held[0], held[1], which names no rows of
  /// these data as the ones it was read from.
  void replaceData(const double* y, const double* offset,
                   const double* weights, const double* active,
                   std::size_t numObservations, double* sigmaInOut,
                   const double* held) {
    // sigma and the variance prior stay fixed on the original scale
    double previousRange = range_;
    double sigmaUnscaled = *sigmaInOut * range_;
    double priorUnscaled = sigmaSqPrior_.scale * range_ * range_;

    y_ = y;
    offset_ = offset;
    numObservations_ = numObservations;
    userWeights_ = weights;
    if (reading_ == WeightsReading::frequency && !countsOwned_)
      counts_ = weights;
    // the mask in force is length-n and n may have changed; the new rows' is
    // held for the read of the range and dropped
    installMask(active);
    yRescaled_.resize(numObservations);
    if (held == nullptr) {
      rescale();
      if (active != nullptr) installMask(nullptr);
    } else {
      scaleRows_.clear();
      min_ = held[0];
      max_ = held[1];
      setWindow();
      formOffsetAdjusted(y_);
      misc_addScalarToVectorInPlace(yRescaled_.data(), numObservations_, -low_);
      misc_scalarMultiplyVectorInPlace(yRescaled_.data(), numObservations_,
                                       1.0 / range_);
      misc_addScalarToVectorInPlace(yRescaled_.data(), numObservations_, -0.5);
      if (range_ == previousRange) return;
    }

    sigmaSqPrior_.scale = priorUnscaled / (range_ * range_);
    *sigmaInOut = sigmaUnscaled / range_;
  }

  /// Re-derives the range and rebuilds the working response under it. The
  /// range is read from rangeResponse less the offset, or from the response
  /// less the offset when rangeResponse is null; the working response is
  /// built from the response in either case. rangeResponse has
  /// numObservations values and is not kept. Where it equals the response
  /// element for element the result is bit for bit the null call's.
  ///
  /// Where a row is out of the likelihood the range is that of the rows in,
  /// unless they hold fewer than two distinct values: every row is then read,
  /// by the path a model with no row out takes.
  void rescale(const double* rangeResponse = nullptr) {
    scaleRows_.clear();
    // an empty response has no min/max to seed from (yRescaled_[0] is OOB); hold
    // the identity scale
    if (numObservations_ == 0) {
      min_ = 0.0;
      max_ = 0.0;
      setWindow();
      return;
    }
    RowsInRange in =
      readRowsIn(rangeResponse != nullptr ? rangeResponse : y_, offset_);
    bool rowsIn = in.anyOut && in.max > in.min;
    if (rangeResponse != nullptr && !rowsIn) {
      formOffsetAdjusted(rangeResponse);
      readRange();
    }
    formOffsetAdjusted(y_);
    if (rangeResponse == nullptr && !rowsIn) readRange();
    if (rowsIn) {
      min_ = in.min;
      max_ = in.max;
      setWindow();
      scaleRows_.resize(numObservations_);
      for (std::size_t i = 0; i < numObservations_; ++i)
        scaleRows_[i] = isRowIn(i);
    }

    misc_addScalarToVectorInPlace(yRescaled_.data(), numObservations_, -low_);
    misc_scalarMultiplyVectorInPlace(yRescaled_.data(), numObservations_,
                                     1.0 / range_);
    misc_addScalarToVectorInPlace(yRescaled_.data(), numObservations_, -0.5);
  }

  const double* y_;
  const double* offset_;
  const double* weights_;      // served: userWeights_ by identity, or composite_
  const double* userWeights_;  // borrowed, the pre-mask pointer
  // under frequency the rows' counts, borrowed: userWeights_, or the owner's
  // (setCounts); null under precision and where every row counts once
  const double* counts_;
  bool countsOwned_ = false;
  std::size_t numObservations_;
  WeightsReading reading_;
  // the observations the rows in stand for, which the sigma posterior's df
  // reads (countRowsIn)
  double rowCount_ = 0.0;
  std::vector<double> activeRows_;  // the raw 0/1 mask; empty when none
  std::vector<double> composite_;   // c_i = w_i a_i, served while masked
  std::vector<double> yRescaled_;
  const unsigned char* membership_ = nullptr;  // borrowed (setMembership)
  // the rows the range in force was read from; empty when every row was
  std::vector<unsigned char> scaleRows_;
  // the host's variance surface s^2(x) on the working scale, or null when
  // homoscedastic; borrowed, and re-installed at every reallocation
  const double* variance_ = nullptr;
  // the recorded pair, and the window the transform reads: range_ and its low
  // end low_, set together by setWindow and nowhere else
  double min_ = 0.0, max_ = 0.0, range_ = 1.0, low_ = -0.5;
  double initialSigma_ = 1.0;
  ChiSquaredScalePrior sigmaSqPrior_;
};

/// A latent family's membership: the caller's 0/1 weights, borrowed, and the
/// active-row mask, held, composed into the rows in, a row in when its weight
/// is 1 and the mask keeps it. The composition is the precision vector those
/// families serve, w_i a_i; empty, the unit-weight fused path, when every row
/// is in, so that a composition of all ones is the same object as none. The
/// host holds the weights to 0 and 1.
class Membership {
public:
  void setWeights(const double* weights) {
    weights_ = weights;
    compose();
  }
  void setMask(const double* active) {
    copyOrClear(mask_, active, numObservations_);
    compose();
  }
  /// ResponseModel::reserveRowsOut, for the family that holds this.
  void reserveRowsOut() {
    mask_.reserve(numObservations_);
    in_.reserve(numObservations_);
  }
  /// New rows: the weights in force and the mask cleared, the number of rows
  /// possibly changing.
  void reset(const double* weights, std::size_t numObservations) {
    weights_ = weights;
    numObservations_ = numObservations;
    mask_.clear();
    compose();
  }
  /// w_i a_i, or null when every row is in.
  const double* served() const { return in_.empty() ? nullptr : in_.data(); }
  double at(std::size_t i) const { return in_.empty() ? 1.0 : in_[i]; }
  bool isIn(std::size_t i) const { return in_.empty() || in_[i] != 0.0; }

private:
  void compose() {
    in_.clear();
    std::size_t i = 0;
    while (i < numObservations_ && weightAt(i) * maskAt(i) != 0.0) ++i;
    if (i == numObservations_) return;
    in_.resize(numObservations_);
    for (i = 0; i < numObservations_; ++i) in_[i] = weightAt(i) * maskAt(i);
  }
  double weightAt(std::size_t i) const {
    return weights_ != nullptr ? weights_[i] : 1.0;
  }
  double maskAt(std::size_t i) const {
    return mask_.empty() ? 1.0 : mask_[i];
  }

  const double* weights_ = nullptr;  // borrowed, 0/1
  std::size_t numObservations_ = 0;
  std::vector<double> mask_;         // the 0/1 mask; empty when none
  std::vector<double> in_;           // w_i a_i; empty when every row is in
};

/// Weights other than 0 and 1 are deliberately unsupported: weighted probit
/// has no exact latent-variable form, so latent draws are unweighted by
/// design; 0/1 weights are membership, composed with the mask. The pre-1.0
/// engine instead scaled the latents by 1 / sqrt(w), which is not a coherent
/// weighted-likelihood model; that scaling was dropped.
class ProbitResponse final : public ResponseModel {
public:
  static constexpr ResponseFacts facts{
    .kind = ResponseKind::probit,
    .admittedByAmplitudeCoupling = true,
    .rescalesLatents = true,
    .takesSharedLevelShift = true,
    .units = ResponseUnits::none,
    .latentScale = LatentScale::standardNormal,
    .latent = Augmentation::truncatedNormal,
    .weights = WeightsMeaning::membership,
    .support = ResponseSupport::binary};

  ProbitResponse(const double* y, const double* offset,
                 std::size_t numObservations,
                 const double* weights = nullptr)
    : y_(y), offset_(offset), numObservations_(numObservations) {
    membership_.reset(weights, numObservations);
    latents_.resize(numObservations);
    working_.resize(numObservations);
    resetRowMarks(numObservations);
    // z = 2 y - 1: -1 for failures, 1 for successes.
    misc_setVectorToConstant(latents_.data(), numObservations, -1.0);
    misc_addVectorsInPlaceWithMultiplier(y, numObservations, 2.0,
                                         latents_.data());
    rebuildWorking();
  }

  double* workingResponse() override { return working_.data(); }
  /// The composed 0/1 membership IS the precision vector here, and null - the
  /// unit-weight fused path - when every row is in.
  const double* workingWeights() const override {
    return membership_.served();
  }
  double caseWeight(std::size_t i) const override {
    return membership_.at(i);
  }
  const double* offset() const override { return offset_; }

  /// An inactive row's truncated-normal draw is SKIPPED, not drawn and
  /// discarded: the primitive is a rejection sampler whose consumption depends
  /// on the bound, so discarding would desynchronize the stream against a
  /// sampler built on the retained rows. Its latents_[i] therefore keeps its
  /// last drawn value - finite, so rebuildWorking and the running residual
  /// never see a NaN - and is stale until the row is active again.
  void refreshLatents(ext_rng* rng, const double* totalFits,
                      double) override {
    for (std::size_t i = 0; i < numObservations_; ++i) {
      if (!membership_.isIn(i)) continue;
      double mean = totalFits[i] + (offset_ != nullptr ? offset_[i] : 0.0);
      double sign = 2.0 * y_[i] - 1.0;
      double z =
        sign * ext_rng_simulateLowerTruncatedNormalScale1(rng, sign * mean, 0.0);
      latents_[i] = !std::isnan(z) ? z : sign * DBL_EPSILON;
      clearRowMark(i);
    }
    rebuildWorking();
  }

  void setActiveRows(const double* active) override {
    membership_.setMask(active);
  }
  void reserveRowsOut() override { membership_.reserveRowsOut(); }

  /// The 0/1 weights compose with the mask in force; z keeps its value, so a
  /// row the composition brings back draws nothing here and the next sweep
  /// draws its latent first.
  void setWeights(const double* weights) override {
    membership_.setWeights(weights);
  }

  double drawSigma(ext_rng*, const double*, double sigma) override {
    return sigma;
  }

  /// z keeps its value, and with it the working response, which reads no y:
  /// the next sweep draws z on the new response's side of zero.
  void setResponse(const double* y, bool, double*) override { y_ = y; }

  void setOffset(const double* offset, bool, double*) override {
    offset_ = offset;
    rebuildWorking();
  }

  void setData(const double* y, const double* offset, const double* weights,
               const double*, const double*, std::size_t numObservations,
               double*) override {
    y_ = y;
    offset_ = offset;
    numObservations_ = numObservations;
    // the new weights, and the mask cleared: length-n and n may have changed
    membership_.reset(weights, numObservations);
    latents_.resize(numObservations);
    working_.resize(numObservations);
    resetRowMarks(numObservations);
    // cold init, z = 2 y - 1
    misc_setVectorToConstant(latents_.data(), numObservations, -1.0);
    misc_addVectorsInPlaceWithMultiplier(y, numObservations, 2.0,
                                         latents_.data());
    rebuildWorking();
  }

  const double* latents() const override { return latents_.data(); }

  void restoreLatents(const double* latents) override {
    std::memcpy(latents_.data(), latents, numObservations_ * sizeof(double));
    rebuildWorking();
  }

  /// z includes the offset, so the working response is rebuilt as
  /// factor z - o rather than scaled as factor (z - o). An inactive row's
  /// latent is not in the model and keeps its value.
  bool scaleLatents(double factor) override {
    for (std::size_t i = 0; i < numObservations_; ++i)
      if (membership_.isIn(i)) latents_[i] *= factor;
    rebuildWorking();
    return true;
  }

  /// log dbinom(y_i, 1, Phi(eta_i)) with eta the latent location f(x) + offset,
  /// via the stable log lower/upper normal tail: log Phi(eta) for a success,
  /// log Phi(-eta) for a failure. A row out, of weight 0 or masked, is not
  /// in the model, so its entry is NaN rather than the finite value its fit
  /// would still give.
  void computeLogLikelihood(const double* totalFits, double,
                            std::size_t numObservations,
                            double* out) const override {
    for (std::size_t i = 0; i < numObservations; ++i) {
      if (!membership_.isIn(i)) {
        out[i] = std::numeric_limits<double>::quiet_NaN();
        continue;
      }
      double eta = totalFits[i] + (offset_ != nullptr ? offset_[i] : 0.0);
      out[i] = ext_pnorm(eta, 0.0, 1.0, y_[i] != 0.0 ? 1 : 0, 1);
    }
  }

private:
  void rebuildWorking() {
    std::memcpy(working_.data(), latents_.data(),
                numObservations_ * sizeof(double));
    if (offset_ != nullptr)
      misc_subtractVectorsInPlace(offset_, numObservations_, working_.data());
  }

  const double* y_;
  const double* offset_;
  std::size_t numObservations_;
  Membership membership_;  // the weights and mask, served as the weights
  std::vector<double> latents_;
  std::vector<double> working_;
};

/// Ordered categorical response by a cumulative probit.
/// A latent z_i = f(x_i) + o_i + N(0, 1) is thresholded by ordered cutpoints
/// -inf = gamma_0 < gamma_1 < ... < gamma_{K-1} < gamma_K = +inf into category
/// y_i = k iff gamma_{k-1} < z_i <= gamma_k; y_ holds the 1-based category
/// index in {1..K}. Scheme A identification: sigma fixed at 1 and gamma_1
/// pinned at 0, so K - 2 interior cutpoints are free and K = 2 collapses to
/// probit. Each sweep first updates the free cutpoints by a marginal
/// random-walk Metropolis step against eta = f + offset with the latents
/// integrated out (the Phi-difference likelihood), then redraws z from the
/// doubly-truncated normal on its category interval - cutpoints before latents.
/// Both go category by category and read each row's normal tails at the
/// cutpoints around it from one place (CategoryRow). The working response, unit
/// working weights and fixed sigma are probit's; so are the boundary
/// categories' one-sided truncation primitives and NaN fallback, so that K = 2
/// draws what probit draws, bit for bit where the data list category 1 first.
/// Weights other than 0 and 1 are unsupported for probit's reason (no coherent
/// weighted latent likelihood), and 0/1 weights are membership, as for probit.
class OrdinalResponse final : public ResponseModel {
public:
  static constexpr ResponseFacts facts{
    .kind = ResponseKind::ordinal,
    .carriesOrdinalThresholds = true,
    .units = ResponseUnits::none,
    .latentScale = LatentScale::notStated,
    .latent = Augmentation::truncatedNormal,
    .weights = WeightsMeaning::membership,
    .support = ResponseSupport::categoryIndex};

  OrdinalResponse(const double* y, const double* offset,
                  std::size_t numObservations, std::size_t numCategories,
                  const double* weights = nullptr)
    : y_(y), offset_(offset), numObservations_(numObservations),
      numCategories_(numCategories) {
    membership_.reset(weights, numObservations);
    latents_.resize(numObservations);
    working_.resize(numObservations);
    resetRowMarks(numObservations);
    gamma_.resize(numCategories - 1);
    proposalScale_.resize(numCategories - 1);
    coldOrdinalThresholds();
    groupStart_.resize(numCategories + 1);
    categoryRows_.reserve(numObservations);
    groupRows();
    coldLatents();
    rebuildWorking();
  }

  double* workingResponse() override { return working_.data(); }
  /// As probit: the composed 0/1 membership is the precision vector, null
  /// when every row is in.
  const double* workingWeights() const override {
    return membership_.served();
  }
  double caseWeight(std::size_t i) const override {
    return membership_.at(i);
  }
  const double* offset() const override { return offset_; }

  void refreshLatents(ext_rng* rng, const double* totalFits,
                      double) override {
    placeRows(totalFits);
    updateOrdinalThresholds(rng);
    drawLatents(rng);
    rebuildWorking();
  }

  /// The groups, and with them the cutpoint target and the proposal scales,
  /// hold the rows in only.
  void setActiveRows(const double* active) override {
    membership_.setMask(active);
    groupRows();
  }
  void reserveRowsOut() override { membership_.reserveRowsOut(); }

  /// The 0/1 weights compose with the mask in force, and the groups follow the
  /// rows in, as at setActiveRows; no latent is drawn here.
  void setWeights(const double* weights) override {
    membership_.setWeights(weights);
    groupRows();
  }

  double drawSigma(ext_rng*, const double*, double sigma) override {
    return sigma;
  }

  /// Embedded-Gibbs y swap: keep the cutpoints and z, and group the rows by
  /// their new categories; the next sweep draws the cutpoints and then z under
  /// the new intervals.
  void setResponse(const double* y, bool, double*) override {
    y_ = y;
    groupRows();
  }

  void setOffset(const double* offset, bool, double*) override {
    offset_ = offset;
    rebuildWorking();
  }

  /// Data swap: keep the cutpoints, whose number is the sampler's whatever
  /// categories the new data hold, and start z at a deterministic point in
  /// each category interval under them, as creation does.
  void setData(const double* y, const double* offset, const double* weights,
               const double*, const double*, std::size_t numObservations,
               double*) override {
    y_ = y;
    offset_ = offset;
    numObservations_ = numObservations;
    // the new weights, and the mask cleared: length-n and n may have changed
    membership_.reset(weights, numObservations);
    latents_.resize(numObservations);
    working_.resize(numObservations);
    resetRowMarks(numObservations);
    categoryRows_.reserve(numObservations);
    groupRows();
    coldLatents();
    rebuildWorking();
  }

  const double* latents() const override { return latents_.data(); }

  void restoreLatents(const double* latents) override {
    std::memcpy(latents_.data(), latents, numObservations_ * sizeof(double));
    rebuildWorking();
  }

  /// The K - 1 finite thresholds gamma_1..gamma_{K-1} (gamma_1 pinned at 0),
  /// the by-name "thresholds" state block: getState reads numOrdinalThresholds()
  /// values from ordinalThresholds(), stateIsValid refuses a state of the wrong
  /// length, and setState restoreOrdinalThresholds() reinstalls them. The
  /// one-based category index rides the existing latents block. Also read by
  /// the component tests.
  const double* ordinalThresholds() const override { return gamma_.data(); }
  std::size_t numOrdinalThresholds() const override { return gamma_.size(); }
  void restoreOrdinalThresholds(const double* gamma) override {
    std::memcpy(gamma_.data(), gamma, gamma_.size() * sizeof(double));
  }

  /// The cutpoints' prior: gamma_1 = 0 and each of the K - 2 gaps
  /// gamma_{s+1} - gamma_s independently log-normal, log gap ~
  /// N(priorLogGapMean_, priorLogGapSd_^2). Public for a draw from it.
  static constexpr double priorLogGapMean_ = 0.0;
  static constexpr double priorLogGapSd_ = 1.5;

  /// log P(y_i = k | eta, gamma) = log(Phi(gamma_k - eta) - Phi(gamma_{k-1} -
  /// eta)), the cumulative-probit category likelihood generalizing probit's
  /// two-tail form; a boundary cutpoint, infinite, leaves a tail of 0.
  void computeLogLikelihood(const double* totalFits, double,
                            std::size_t numObservations,
                            double* out) const override {
    for (std::size_t i = 0; i < numObservations; ++i) {
      if (!isActive(i)) {
        out[i] = std::numeric_limits<double>::quiet_NaN();
        continue;
      }
      double eta = totalFits[i] + (offset_ != nullptr ? offset_[i] : 0.0);
      int k = category(i);
      out[i] = std::log(ext_normalIntervalProbability(
        ext_signedNormalTail(cutAt(k - 1) - eta),
        ext_signedNormalTail(cutAt(k) - eta)
      ));
    }
  }

private:
  friend struct TestPeer;

  /// A row in, in its category's group. The groups change with the response,
  /// the weights, the mask and the data (groupRows). The rest is one sweep's
  /// alone: placeRows() writes it at the sweep's start from the fits, offset
  /// and cutpoints then in force, and an accepted cutpoint moves the tails of
  /// the two groups it bounds, so no setter has any of it to keep in step.
  struct CategoryRow {
    std::size_t row;
    double eta; ///< the latent's mean, totalFits + offset
    /// ext_signedNormalTail of the cutpoints below and above the row's category
    /// and of the one proposed, each less eta. Unset, and unread, where no free
    /// cutpoint bounds the category: in category 1, and at K = 2.
    double lowerTail, upperTail, proposedTail;

    double tailAt(double cutpoint) const {
      return ext_signedNormalTail(cutpoint - eta);
    }
  };

  /// The rows in of category k, 1 to K.
  std::span<CategoryRow> group(std::size_t k) {
    const std::size_t start = groupStart_[k - 1];
    return {categoryRows_.data() + start, groupStart_[k] - start};
  }

  /// Files every row in under its category, in row order, and rescales the
  /// proposals by the counts. A row out is in no group, so that every sum and
  /// draw is over the retained subsample. Allocates nothing where every row has
  /// its room already.
  void groupRows() {
    std::fill(groupStart_.begin(), groupStart_.end(), std::size_t{0});
    for (std::size_t i = 0; i < numObservations_; ++i)
      if (isActive(i))
        ++groupStart_[categoryIndex(i)];
    std::size_t end = 0;
    for (std::size_t& bound : groupStart_) {
      end += bound;
      bound = end;
    }
    categoryRows_.resize(end);
    // each bound is its group's end, and walks down to its start
    for (std::size_t i = numObservations_; i-- > 0;)
      if (isActive(i))
        categoryRows_[--groupStart_[categoryIndex(i)]].row = i;
    computeScales();
  }

  /// Locates every row in at the fits and offset in force and, where a free
  /// cutpoint bounds its category, takes its tails at both of its cutpoints.
  void placeRows(const double* totalFits) {
    for (CategoryRow& r : categoryRows_)
      r.eta = totalFits[r.row] + (offset_ != nullptr ? offset_[r.row] : 0.0);
    if (numCategories_ == 2)
      return;
    for (std::size_t k = 2; k <= numCategories_; ++k) {
      const int ki = static_cast<int>(k);
      const double lower = cutAt(ki - 1), upper = cutAt(ki);
      for (CategoryRow& r : group(k)) {
        r.lowerTail = r.tailAt(lower);
        r.upperTail = r.tailAt(upper);
      }
    }
  }

  int category(std::size_t i) const { return static_cast<int>(y_[i]); }
  /// Row i's category counted from 0, where its group's bound is.
  std::size_t categoryIndex(std::size_t i) const {
    assert(y_[i] >= 1.0 && y_[i] <= static_cast<double>(numCategories_));
    return static_cast<std::size_t>(category(i) - 1);
  }

  /// Whether row i is in the data set this sweep, of weight 1 and kept by
  /// the mask; true throughout when every row is in.
  bool isActive(std::size_t i) const { return membership_.isIn(i); }

  /// gamma_s with the sentinels gamma_0 = -inf and gamma_K = +inf; the finite
  /// cutpoints live at gamma_[s - 1].
  double cutAt(int s) const {
    if (s <= 0) return -std::numeric_limits<double>::infinity();
    if (s >= static_cast<int>(numCategories_))
      return std::numeric_limits<double>::infinity();
    return gamma_[s - 1];
  }

  /// log of the normal log-gap prior N(log d; mean, sd) times the 1/d Jacobian
  /// of delta = log d, up to an additive constant; the exact-posterior gate
  /// integrates this same pushed-forward density (section 7).
  double logGapTarget(double d) const {
    if (!(d > 0.0)) return -std::numeric_limits<double>::infinity();
    double delta = std::log(d);
    double z = (delta - priorLogGapMean_) / priorLogGapSd_;
    return -0.5 * z * z - delta;
  }

  /// Cutpoints at the default prior spacing exp(mean): gamma_s = (s - 1) *
  /// spacing with gamma_1 = 0 pinned.
  void coldOrdinalThresholds() {
    double spacing = std::exp(priorLogGapMean_);
    for (std::size_t s = 1; s < numCategories_; ++s)
      gamma_[s - 1] = static_cast<double>(s - 1) * spacing;
  }

  /// z at a deterministic point in each category interval (interval midpoint, or
  /// one unit past a boundary cutpoint), the ordinal analog of probit's
  /// z = 2 y - 1; the first sweep's draw replaces it.
  void coldLatents() {
    for (std::size_t i = 0; i < numObservations_; ++i) {
      int k = category(i);
      if (k <= 1) latents_[i] = gamma_[0] - 1.0;
      else if (k >= static_cast<int>(numCategories_))
        latents_[i] = gamma_[numCategories_ - 2] + 1.0;
      else latents_[i] = 0.5 * (gamma_[k - 2] + gamma_[k - 1]);
    }
  }

  /// Fixed count-derived random-walk scale for each free cutpoint gamma_s:
  /// c / sqrt(n_s + n_{s+1}) (section 3), floored so an empty adjacent pair
  /// still moves under the prior.
  void computeScales() {
    for (std::size_t s = 2; s < numCategories_; ++s) {
      double denom = static_cast<double>(group(s).size() + group(s + 1).size());
      proposalScale_[s - 1] =
        proposalScaleConstant_ / std::sqrt(denom > 1.0 ? denom : 1.0);
    }
  }

  /// One marginal random-walk Metropolis pass over the free cutpoints gamma_2..
  /// gamma_{K-1} against eta = totalFits + offset, latents integrated out.
  /// Plain symmetric normal proposal; an out-of-order proposal has acceptance 0
  /// and is rejected before the accept draw; an in-bounds proposal is accepted
  /// on the two-adjacent-cell likelihood ratio times the prior ratio. Consumes
  /// no rng when there are no free cutpoints, so K = 2 stays probit.
  void updateOrdinalThresholds(ext_rng* rng) {
    for (std::size_t s = 2; s < numCategories_; ++s) {
      int si = static_cast<int>(s);
      double proposal = gamma_[s - 1] +
        proposalScale_[s - 1] * ext_rng_simulateStandardNormal(rng);
      if (proposal <= cutAt(si - 1) || proposal >= cutAt(si + 1))
        continue;
      double logAccept = ordinalThresholdLogAcceptance(s, proposal);
      if (std::log(ext_rng_simulateContinuousUniform(rng)) < logAccept)
        acceptOrdinalThreshold(s, proposal);
    }
  }

  /// Moves gamma_s to the \p proposal ordinalThresholdLogAcceptance last read:
  /// the upper cutpoint of category s and the lower one of s + 1.
  void acceptOrdinalThreshold(std::size_t s, double proposal) {
    gamma_[s - 1] = proposal;
    for (CategoryRow& r : group(s))
      r.upperTail = r.proposedTail;
    for (CategoryRow& r : group(s + 1))
      r.lowerTail = r.proposedTail;
  }

  /// log acceptance for gamma_s -> proposal: only categories s and s + 1 change
  /// (gamma_s is their shared cutpoint), plus the two log-gaps gamma_s touches.
  /// Leaves the proposal's tail in the rows of both.
  double ordinalThresholdLogAcceptance(std::size_t s, double proposal) {
    LogProductSum<1> ratio;
    // a row's category at the proposed cutpoint, over that at the current one
    const auto addRow = [&](const CategoryRow& r, double proposedProbability) {
      const double probability =
        ext_normalIntervalProbability(r.lowerTail, r.upperTail);
      ratio.add({proposedProbability / probability}, 1.0);
    };
    for (CategoryRow& r : group(s)) {
      r.proposedTail = r.tailAt(proposal);
      addRow(r, ext_normalIntervalProbability(r.lowerTail, r.proposedTail));
    }
    for (CategoryRow& r : group(s + 1)) {
      r.proposedTail = r.tailAt(proposal);
      addRow(r, ext_normalIntervalProbability(r.proposedTail, r.upperTail));
    }
    const int si = static_cast<int>(s);
    const double current = gamma_[s - 1];
    const double lo = cutAt(si - 1), hi = cutAt(si + 1);
    double logPrior = logGapTarget(proposal - lo) - logGapTarget(current - lo);
    if (s < numCategories_ - 1)  // finite upper gap only below the top cutpoint
      logPrior += logGapTarget(hi - proposal) - logGapTarget(hi - current);
    return ratio.total()[0] + logPrior;
  }

  /// Redraw z_i from N(eta_i, 1) on its category interval (gamma_{y_i-1},
  /// gamma_{y_i}], category by category. Boundary categories keep probit's
  /// one-sided rejection primitives and sign * DBL_EPSILON NaN fallback, so
  /// that K = 2 is probit (the top category's fallback raised to its bound when
  /// that is positive); interior categories use the doubly-truncated primitive
  /// with a midpoint fallback. A row out is not drawn for probit's reason (the
  /// primitives are rejection samplers), leaving its z stale but finite.
  void drawLatents(ext_rng* rng) {
    const double lowest = gamma_.front(), highest = gamma_.back();
    for (const CategoryRow& r : group(1)) {
      double z = ext_rng_simulateUpperTruncatedNormalScale1(rng, r.eta, lowest);
      setLatent(r.row, !std::isnan(z) ? z : -DBL_EPSILON);
    }
    for (std::size_t k = 2; k < numCategories_; ++k) {
      const double lower = gamma_[k - 2], upper = gamma_[k - 1];
      for (const CategoryRow& r : group(k)) {
        double z = ext_rng_simulateTruncatedNormalGivenTails(
          rng,
          r.eta,
          lower,
          upper,
          r.lowerTail,
          r.upperTail
        );
        setLatent(r.row, !std::isnan(z) ? z : 0.5 * (lower + upper));
      }
    }
    for (const CategoryRow& r : group(numCategories_)) {
      double z =
        ext_rng_simulateLowerTruncatedNormalScale1(rng, r.eta, highest);
      // probit's +DBL_EPSILON at K = 2 (highest 0), the bound itself above
      setLatent(r.row, !std::isnan(z) ? z : std::max(highest, DBL_EPSILON));
    }
  }

  void setLatent(std::size_t i, double z) {
    latents_[i] = z;
    clearRowMark(i);
  }

  void rebuildWorking() {
    std::memcpy(working_.data(), latents_.data(),
                numObservations_ * sizeof(double));
    if (offset_ != nullptr)
      misc_subtractVectorsInPlace(offset_, numObservations_, working_.data());
  }

  static constexpr double proposalScaleConstant_ = 2.5;

  const double* y_;
  const double* offset_;
  std::size_t numObservations_;
  std::size_t numCategories_;
  std::vector<double> gamma_;          // finite cutpoints gamma_1..gamma_{K-1}
  std::vector<double> proposalScale_;  // per free cutpoint; index 0 unused
  Membership membership_;  // the weights and mask, served as the weights
  std::vector<CategoryRow> categoryRows_; // the rows in, group by group
  std::vector<std::size_t> groupStart_; // of category k at k - 1; then the end
  std::vector<double> latents_;
  std::vector<double> working_;
};

/// Logistic via Polya-Gamma augmentation (Polson, Scott & Windle 2013):
/// given the fit eta_i = f(x_i) + offset_i, omega_i ~ PG(1, eta_i), and
/// kappa_i / omega_i with kappa_i = y_i - 0.5 is conditionally
/// N(eta_i, 1 / omega_i). The backfitting engine therefore sees working
/// response kappa_i / omega_i - offset_i under per-iteration precision
/// weights omega_i, running the same weighted conjugate updates as a
/// weighted gaussian with sigma fixed at 1. Case weights are frequency
/// weights, the augmentation's own shape parameter rather than a precision:
/// a row of weight w stands for w copies of its observation, w a whole
/// number or not, its likelihood term raised to the power w.
/// latents() exposes the omega draws.
///
/// A binomial response holds per-row trials n_i beside y, which then holds
/// the successes k_i: a row of weight w draws omega_i ~ PG(w n_i, eta_i) and
/// its kappa is w (k_i - n_i / 2), the sum of its w n_i single trials'. A row
/// of zero trials is out of the likelihood, as a masked row is, and reports a
/// log-likelihood of 0. With null trials every expression is the binary
/// one, operand for operand.
class LogisticResponse final : public ResponseModel {
public:
  static constexpr ResponseFacts facts{
    .kind = ResponseKind::logistic,
    .takesTrials = true,
    .admittedByAmplitudeCoupling = true,
    .scoresScaledFits = true,
    .takesSharedLevelShift = true,
    .units = ResponseUnits::none,
    .latentScale = LatentScale::logisticDistribution,
    .latent = Augmentation::polyaGamma,
    .weights = WeightsMeaning::counts,
    .support = ResponseSupport::binary};

  /// weights are frequency weights, finite and non-negative (a 0 the row out
  /// of the likelihood as the mask leaves it), or null for unit weights; the
  /// host validates them. A row's Polya-Gamma latent is PG(w, psi), drawn by
  /// PolyaGammaRows' rule, whose split draws a whole w as the sum of w
  /// independent PG(1, psi) variates, so null weights reproduce the
  /// unweighted stream bit for bit. trials, where not null, are the binomial
  /// trials (whole, at most the host's cap), y the successes in them.
  LogisticResponse(const double* y, const double* offset,
                   const double* weights, std::size_t numObservations,
                   const double* trials = nullptr)
    : y_(y), offset_(offset), weights_(weights), trials_(trials),
      numObservations_(numObservations) {
    omega_.resize(numObservations);
    working_.resize(numObservations);
    resetRowMarks(numObservations);
    if (trials_ != nullptr) computeLogChoose();
    coldStart();
    composeRowsIn();
  }

  double* workingResponse() override { return working_.data(); }
  /// The Polya-Gamma draws, or a_i omega_i from a SEPARATE composite while a
  /// mask or a zero-trial row is in force. The zero is never written into
  /// omega_ itself: the working response divides by it, and 0 * inf in the
  /// node kernels is a NaN.
  const double* workingWeights() const override {
    return rowsIn_.empty() ? omega_.data() : composite_.data();
  }
  /// The row's count, times its trials on a binomial response: the number of
  /// single-trial observations it stands for.
  double caseWeight(std::size_t i) const override {
    if (!isActive(i)) return 0.0;
    if (trials_ != nullptr)
      return weights_ != nullptr ? weights_[i] * trials_[i] : trials_[i];
    return weights_ != nullptr ? weights_[i] : 1.0;
  }
  const double* offset() const override { return offset_; }

  /// An inactive row's PG draw is SKIPPED, not drawn and discarded: the
  /// primitive is a rejection sampler whose consumption depends on psi, so a
  /// discard would desynchronize the stream against a sampler built on the
  /// retained rows. Its omega_ and working_ keep their last values, which are
  /// finite and positive, and are stale until the row is active again.
  ///
  /// Each row is drawn by PolyaGammaRows' rule at polyaGammaShape(i). A
  /// cancel polled inside the draws throws RefreshCanceled with the row being
  /// drawn left as it was, so every row holds this sweep's draw or the
  /// previous one; the rows are conditionally independent given the fits, so
  /// redrawing any subset of them is itself a valid Gibbs step. A forced
  /// draw's refusal leaves the rows the same way.
  void refreshLatents(ext_rng* rng, const double* totalFits,
                      double) override {
    try {
      for (std::size_t i = 0; i < numObservations_; ++i) {
        if (!isActive(i)) continue;
        double offset = offset_ != nullptr ? offset_[i] : 0.0;
        double psi = totalFits[i] + offset;
        double omega = omega_[i];
        const RowDraw drawn =
          polyaGammaRows_.draw(i, polyaGammaShape(i), psi, rowIsMarked(i),
                               rng, refreshPoll_, omega);
        if (drawn == RowDraw::stopped) throw RefreshCanceled();
        omega_[i] = omega;
        working_[i] = kappa(i) / omega - offset;
        if (drawn == RowDraw::drawn) clearRowMark(i);
      }
    } catch (...) {
      recompose();
      throw;
    }
    recompose();
  }

  /// The mask composes with the counts: a row is in when the mask keeps it
  /// and its count is positive, so a row of count 0, like a binomial row of
  /// zero trials, stays out whatever the mask and consumes no variate.
  void setActiveRows(const double* active) override {
    copyOrClear(activeRows_, active, numObservations_);
    composeRowsIn();
  }
  void reserveRowsOut() override {
    activeRows_.reserve(numObservations_);
    rowsIn_.reserve(numObservations_);
    composite_.reserve(numObservations_);
  }

  double drawSigma(ext_rng*, const double*, double sigma) override {
    return sigma;
  }

  /// The setters keep omega and rebuild the working response from it, so it
  /// stays w (y - n / 2) / omega - offset at every row, an inactive one
  /// included, under the response, counts and offset in force. The next
  /// sweep draws omega against them before the trees read either.
  void setResponse(const double* y, bool, double*) override {
    y_ = y;
    if (trials_ != nullptr) computeLogChoose();
    rebuildWorking();
  }

  /// The weights are the Polya-Gamma shape; an omega drawn under the old ones
  /// stands until the next sweep draws it as PG(w n, psi) under these. The
  /// rows of weight 0 are recomposed out, and a row a positive weight brings
  /// back draws nothing here.
  void setWeights(const double* weights) override {
    weights_ = weights;
    composeRowsIn();
    rebuildWorking();
  }

  const double* trials() const override { return trials_; }

  /// New successes and trials: the log choose constants recomputed, the rows
  /// of zero trials recomposed out, and the working response rebuilt from
  /// omega at every row; omega stands, and the next sweep draws it as
  /// PG(w n, psi) under the new trials first.
  bool setBinomialCounts(const double* successes,
                         const double* trials) override {
    if (trials_ == nullptr || successes == nullptr || trials == nullptr)
      return false;
    y_ = successes;
    trials_ = trials;
    computeLogChoose();
    composeRowsIn();
    rebuildWorking();
    return true;
  }

  /// The offset may arrive in the buffer the old one was read from, so the
  /// working response is rebuilt from omega rather than shifted by a
  /// difference of the two.
  void setOffset(const double* offset, bool, double*) override {
    offset_ = offset;
    rebuildWorking();
  }

  /// A binomial response takes the new trials, one per new row, the
  /// successes in y. At an unchanged row count each row keeps its omega, as
  /// the start the next sweep's draw replaces; at another count every row
  /// cold-starts.
  void setData(const double* y, const double* offset, const double* weights,
               const double* trials, const double*,
               std::size_t numObservations, double*) override {
    const bool keepLatents = numObservations == numObservations_;
    if (trials_ != nullptr) trials_ = trials;
    y_ = y;
    offset_ = offset;
    weights_ = weights;
    numObservations_ = numObservations;
    activeRows_.clear();  // length-n and n may have changed
    rowsIn_.clear();
    composite_.clear();
    omega_.resize(numObservations);
    working_.resize(numObservations);
    resetRowMarks(numObservations);
    if (trials_ != nullptr) computeLogChoose();
    if (keepLatents) rebuildWorking();
    else coldStart();
    composeRowsIn();
  }

  const double* latents() const override { return omega_.data(); }
  PolyaGammaRows* polyaGammaRows() override { return &polyaGammaRows_; }
  const PolyaGammaRows* polyaGammaRows() const override {
    return &polyaGammaRows_;
  }
  /// Row i's Polya-Gamma shape: its weight, times its trials on a binomial
  /// response.
  double polyaGammaShape(std::size_t i) const override {
    if (trials_ == nullptr) return weights_ != nullptr ? weights_[i] : 1.0;
    double shape = trials_[i];
    if (weights_ != nullptr) shape *= weights_[i];
    return shape;
  }
  bool canHoldLatents(const double* latents,
                      std::size_t numObservations) const override {
    return allPositiveAndFinite(latents, numObservations);
  }

  void restoreLatents(const double* latents) override {
    std::memcpy(omega_.data(), latents, numObservations_ * sizeof(double));
    rebuildWorking();
    recompose();
  }

  /// w_i log dbinom(y_i, 1, plogis(eta_i)) with eta the log-odds f(x) + offset
  /// and w_i the row's weight (1 unweighted): -log(1 + exp(-eta)) for a
  /// success, -log(1 + exp(eta)) for a failure. A binomial row reports
  /// w_i log dbinom(k_i, n_i, plogis(eta_i)), its log choose constant
  /// included, and a row of zero trials 0. A row the mask or a count of 0
  /// leaves out is not in the model, so its entry is NaN rather than the
  /// value its fit would give.
  void computeLogLikelihood(const double* totalFits, double,
                            std::size_t numObservations,
                            double* out) const override {
    for (std::size_t i = 0; i < numObservations; ++i) {
      if ((!activeRows_.empty() && activeRows_[i] == 0.0) ||
          (weights_ != nullptr && weights_[i] == 0.0)) {
        out[i] = std::numeric_limits<double>::quiet_NaN();
        continue;
      }
      double eta = totalFits[i] + (offset_ != nullptr ? offset_[i] : 0.0);
      out[i] = rowLogLikelihood(i, eta);
    }
  }

  /// computeLogLikelihood's terms summed over the rows in at the scaled
  /// location, to rounding. A row of n trials (1 on a binary response), m of
  /// them on the side its log-odds eta speak against, has
  ///   -n log(1 + e^-|eta|) - m |eta|
  /// beside its log choose constant: no term cancels another, and the logs'
  /// factors lie in (1, 2].
  double logLikelihoodAtScaledFits(const double* scaled,
                                   const double* unscaled,
                                   double factor) const override {
    LogProductSum<1> logs;
    double linear = 0.0;
    for (std::size_t i = 0; i < numObservations_; ++i) {
      if (!isActive(i)) continue;
      double eta = factor * scaled[i];
      if (unscaled != nullptr) eta += unscaled[i];
      if (offset_ != nullptr) eta += offset_[i];
      const double size = std::fabs(eta);
      const double weight = weights_ != nullptr ? weights_[i] : 1.0;
      const double trials = trials_ != nullptr ? trials_[i] : 1.0;
      const double against = eta > 0.0 ? trials - y_[i] : y_[i];
      logs.add({1.0 + std::exp(-size)}, weight * trials);
      // an infinite eta that no trial speaks against has a likelihood of 1
      linear += weight * against * (against != 0.0 ? size : 0.0);
      if (trials_ != nullptr)
        linear -= weight * logChoose_[i];
    }
    return -(logs.total()[0] + linear);
  }

private:
  /// Row i's term of the log-likelihood at log-odds eta, the row in the
  /// likelihood: its count times log dbinom(y_i, 1, plogis(eta)), or on a
  /// binomial response log dbinom(k_i, n_i, plogis(eta)) with its log choose
  /// constant.
  double rowLogLikelihood(std::size_t i, double eta) const {
    double ll;
    if (trials_ != nullptr)
      ll = -y_[i] * logOnePlusExp(-eta) -
           (trials_[i] - y_[i]) * logOnePlusExp(eta) + logChoose_[i];
    else
      ll = y_[i] != 0.0 ? -logOnePlusExp(-eta) : -logOnePlusExp(eta);
    return (weights_ != nullptr ? weights_[i] : 1.0) * ll;
  }

  /// Whether row i is in the data set this sweep: kept by the mask, of a
  /// positive count and, on a binomial response, of at least one trial; true
  /// throughout when none leaves a row out.
  bool isActive(std::size_t i) const {
    return rowsIn_.empty() || rowsIn_[i] != 0.0;
  }

  /// w (y - n / 2), n = 1 on a binary response. A row of count 0, out of
  /// the likelihood, is stated at a count of 1, so its working response is
  /// the one a masked row of count 1 holds and its fitted value is bitwise
  /// that row's.
  double kappa(std::size_t i) const {
    double half = trials_ != nullptr ? 0.5 * trials_[i] : 0.5;
    double weight =
      weights_ != nullptr && weights_[i] != 0.0 ? weights_[i] : 1.0;
    return weight * (y_[i] - half);
  }

  /// log choose(n_i, k_i) per row, R's lchoose, read by the log-likelihood.
  void computeLogChoose() {
    logChoose_.resize(numObservations_);
    for (std::size_t i = 0; i < numObservations_; ++i)
      logChoose_[i] = ext_lchoose(trials_[i], y_[i]);
  }

  /// The rows in: the mask, less the rows of count 0 and a binomial
  /// response's rows of zero trials; empty where none leaves a row out.
  void composeRowsIn() {
    rowsIn_ = activeRows_;
    if (trials_ != nullptr || weights_ != nullptr) {
      std::size_t i = 0;
      while (i < numObservations_ && !lacksUnits(i)) ++i;
      if (i < numObservations_) {
        if (rowsIn_.empty()) rowsIn_.assign(numObservations_, 1.0);
        for (; i < numObservations_; ++i)
          if (lacksUnits(i)) rowsIn_[i] = 0.0;
      }
    }
    if (rowsIn_.empty()) return;
    composite_.resize(numObservations_);
    recompose();
  }

  /// Whether row i stands for no single-trial observation: a count of 0 or,
  /// on a binomial response, zero trials.
  bool lacksUnits(std::size_t i) const {
    return (weights_ != nullptr && weights_[i] == 0.0) ||
           (trials_ != nullptr && trials_[i] == 0.0);
  }

  /// c_i = a_i omega_i, the served precisions while a row is out; a no-op
  /// otherwise, when omega_ is served by identity.
  void recompose() {
    if (rowsIn_.empty()) return;
    for (std::size_t i = 0; i < numObservations_; ++i)
      composite_[i] = rowsIn_[i] * omega_[i];
  }

  /// Deterministic cold start, the analog of probit's z = 2 y - 1: omega
  /// at PG(b, 0)'s mean of b/4, b the row's shape, so the working response
  /// starts at 4 (y - 1/2) - offset independent of the weight, and on a
  /// binomial row at 4 (k / n - 1/2) - offset; real draws replace it after
  /// the first tree sweep. A row of no units, out of the likelihood, starts
  /// at a quarter, positive and finite, a binomial one of zero trials at
  /// -2 - offset.
  void coldStart() {
    for (std::size_t i = 0; i < numObservations_; ++i) {
      double offset = offset_ != nullptr ? offset_[i] : 0.0;
      double shape = polyaGammaShape(i);
      omega_[i] = 0.25 * (shape > 0.0 ? shape : 1.0);
      working_[i] =
        trials_ == nullptr
          ? 4.0 * (y_[i] - 0.5) - offset
          : 4.0 * (y_[i] / std::max(trials_[i], 1.0) - 0.5) - offset;
    }
  }

  /// w (y - n / 2) / omega - offset from the omega in place, every row, in
  /// the expression refreshLatents writes, so a rebuild is bitwise the
  /// draw's.
  void rebuildWorking() {
    for (std::size_t i = 0; i < numObservations_; ++i) {
      double offset = offset_ != nullptr ? offset_[i] : 0.0;
      working_[i] = kappa(i) / omega_[i] - offset;
    }
  }

  const double* y_;
  const double* offset_;
  const double* weights_;
  const double* trials_;  // a binomial response's, null for a binary one
  std::size_t numObservations_;
  PolyaGammaRows polyaGammaRows_;
  std::vector<double> activeRows_;  // the 0/1 mask; empty when none
  std::vector<double> rowsIn_;      // the mask less rows of no units
  std::vector<double> composite_;   // c_i = a_i omega_i, served while out
  std::vector<double> logChoose_;   // log choose(n_i, k_i), binomial only
  std::vector<double> omega_;
  std::vector<double> working_;
};

/// The response family for a multinomial (softmax) chain: a thin shell whose
/// single-location seams are vestigial. The K interleaved Polya-Gamma draws,
/// the per-forest working responses, and the level-centering move all live in
/// MultinomialForestCombiner (combiner.hpp), which owns the category labels;
/// this family carries no sigma (fixed, like the binary families) and no
/// latents. refreshLatents and drawSigma are no-ops, and the log-likelihood
/// channel is left NaN-flagged (the default computeLogLikelihood): storeSample
/// scores one forest's fits, which cannot see the K-blend, so
/// logLikelihoodIsDefined() = false is the reporting map's answer (the same
/// choice the Bayesian causal forest (BCF) family makes). fitScale/fitShift
/// are identity so storeSample passes the softmax
/// probabilities the combiner writes through unchanged.
class MultinomialResponse final : public ResponseModel {
public:
  static constexpr ResponseFacts facts{
    .kind = ResponseKind::multinomial,
    .units = ResponseUnits::none,
    .latentScale = LatentScale::notStated,
    .latent = Augmentation::none,
    .weights = WeightsMeaning::counts,
    .support = ResponseSupport::categoryCounts};

  explicit MultinomialResponse(std::size_t numObservations)
    : numObservations_(numObservations) {
    working_.assign(numObservations, 0.0);
    resetRowMarks(numObservations);
  }

  // The combiner owns the working response and precisions; the sweep still
  // reads these, then hands them to formForestResponse, which ignores them.
  double* workingResponse() override { return working_.data(); }
  const double* workingWeights() const override { return nullptr; }
  const double* offset() const override { return nullptr; }

  // Layout guard - the sweep calls no refresh for a family with no latents(),
  // so this is never reached there; a future non-no-op refreshLatents would be
  // handed combinedFits' K x n softmax buffer and must NOT read it as one
  // channel (it is K per observation).
  void refreshLatents(ext_rng*, const double* combinedFits, double) override {
    (void) combinedFits;
  }

  double drawSigma(ext_rng*, const double*, double sigma) override {
    return sigma;
  }

  /// The active-row mask is held IN THE COMBINER: this family has no
  /// precisions of its own (workingWeights() is null and the coupling discards
  /// the chain's), so the mask has nothing to compose into here and lands on
  /// the K interleaved Polya-Gamma precisions MultinomialForestCombiner owns.
  /// Chain::setActiveRows forwards it there after this returns, and a
  /// MultinomialResponse is constructed only alongside that coupling.
  void setActiveRows(const double*) override {}
  void reserveRowsOut() override {}

  // The multinomial response is the borrowed n x K count matrix on the spec,
  // which a flat double* cannot express; the softmax is invariant to a common
  // per-observation shift, so a flat offset points exactly along the null
  // direction and a meaningful one would be n x K too. Both setResponse and
  // setOffset are therefore intentional no-ops that only satisfy the
  // interface. The bridge refuses BOTH mutations on a multi-forest sampler
  // whose coupling does not opt in, and this one does not, so neither no-op is
  // reachable rather than surprising.
  void setResponse(const double*, bool, double*) override {}
  void setOffset(const double*, bool, double*) override {}
  void setData(const double*, const double*, const double*, const double*,
               const double*, std::size_t numObservations, double*) override {
    numObservations_ = numObservations;
    working_.assign(numObservations, 0.0);
    resetRowMarks(numObservations);
  }

private:
  std::size_t numObservations_;
  std::vector<double> working_;
};

/// Accelerated failure time, log-normal error:
///   log T_i = f(x_i) + offset_i + sigma * eps_i,   eps_i ~ N(0, 1).
/// The forest fits log T on the log scale exactly as GaussianResponse, which
/// this contains over a mutable log-time buffer it borrows to that Gaussian
/// as the response. Right-censored observations (status 0) carry a latent
/// log-time redrawn each sweep from the normal truncated below at the observed
/// log censoring time, so it enters the conjugate sigma draw as data;
/// uncensored ones (status 1) are fixed Gaussian data. With no censored
/// observations refreshLatents is a no-op and every hook delegates, so the fit
/// is BIT-IDENTICAL to a Gaussian fit on log T (the reduction gate). Weights
/// are unsupported (a weighted truncated-latent draw is not a coherent
/// likelihood; the host rejects them). State rides the existing `latents`
/// (logT_) and `fit.scale` (the Gaussian scale) blocks unchanged.
///
/// The response range is never read from a draw. At creation and at every
/// re-derivation (setResponse, setData, setOffset) it is the minimum and
/// maximum of the observed log-time less the offset, an event's time and a
/// censored row's censoring time, over the rows the mask in force keeps, so
/// chains whose drawn times differ share one transform.
class AFTResponse final : public ResponseModel {
public:
  static constexpr ResponseFacts facts{
    .kind = ResponseKind::aft,
    .hasResidualScale = true,
    .precisionChannelFree = true,
    .carriesCensoring = true,
    .units = ResponseUnits::range,
    .latentScale = LatentScale::fromResponse,
    .latent = Augmentation::truncatedNormal,
    .weights = WeightsMeaning::none,
    .support = ResponseSupport::real};

  /// logTime holds log of the observed time (event or censoring time);
  /// status[i] != 0 marks an uncensored event, 0 a right-censored observation
  /// whose logTime is its truncation lower bound. offset may be null, and so
  /// may \p active, the 0/1 mask in force from the start (GaussianResponse).
  AFTResponse(const double* logTime, const double* status, const double* offset,
              std::size_t numObservations, double sigmaEstimate, double sigmaDf,
              double sigmaRawScale, const double* active = nullptr)
    : numObservations_(numObservations),
      logT_(logTime, logTime + numObservations) {
    for (std::size_t i = 0; i < numObservations; ++i)
      if (status == nullptr || status[i] == 0.0) {
        censoredIndices_.push_back(i);
        censorBound_.push_back(logTime[i]);
      }
    copyOrClear(activeRows_, active, numObservations);
    gaussian_ = std::make_unique<GaussianResponse>(
      logT_.data(), offset, nullptr, numObservations, sigmaEstimate, sigmaDf,
      sigmaRawScale, WeightsReading::precision, active);
    resetRowMarks(numObservations);
  }

  double* workingResponse() override { return gaussian_->workingResponse(); }
  const double* workingWeights() const override {
    return gaussian_->workingWeights();
  }
  double caseWeight(std::size_t i) const override {
    return isActive(i) ? 1.0 : 0.0;
  }
  const double* offset() const override { return gaussian_->offset(); }

  /// Redraw each censored log-time from N(f + offset, s_i^2) truncated below
  /// at its log censoring time, mapping the internal-scale fit back to the log
  /// scale through the public accessors, then rebuild the working response
  /// under the fixed scale. A no-op with no censored observations. An inactive
  /// censored row's redraw is SKIPPED for probit's reason (the truncated-normal
  /// primitive is a rejection sampler), leaving its log-time stale but finite.
  ///
  /// s_i is the row's own sqrt(s^2(x_i)) under a variance surface - the exact
  /// conditional, the rows being conditionally independent given (f, s) - and
  /// the literal scalar sigma * scale without one, so the homoscedastic draw
  /// stream is untouched.
  void refreshLatents(ext_rng* rng, const double* totalFits,
                      double sigma) override {
    if (censoredIndices_.empty()) return;
    double scale = gaussian_->fitScale();
    double shift = gaussian_->fitShift();
    double sd = sigma * scale;
    const double* offset = gaussian_->offset();
    for (std::size_t k = 0; k < censoredIndices_.size(); ++k) {
      std::size_t i = censoredIndices_[k];
      if (!isActive(i)) continue;
      double mean = scale * totalFits[i] + shift +
                    (offset != nullptr ? offset[i] : 0.0);
      double rowSd =
        variance_ != nullptr ? std::sqrt(variance_[i]) * scale : sd;
      double draw =
        ext_rng_simulateLowerTruncatedNormal(rng, mean, rowSd, censorBound_[k]);
      logT_[i] = !std::isnan(draw) ? draw : censorBound_[k];
      clearRowMark(i);
    }
    rebuildWorking();
  }

  /// The surface AFT's three residual-scale readers take in place of the
  /// pinned sigma: the censored draw and the log-likelihood. NOT forwarded to the contained Gaussian, whose density is
  /// unreachable through this model - only its transform and working response
  /// are used.
  void setVarianceSurface(const double* variance) override {
    variance_ = variance;
  }

  /// The mask goes into the contained Gaussian's weights, so the node
  /// statistics and the sigma posterior's degrees of freedom inherit it through
  /// the same recount a masked gaussian gets; the response transform is held
  /// where it was, as it is under a change of weights, and a later
  /// re-derivation reads the rows the mask keeps.
  void setActiveRows(const double* active) override {
    copyOrClear(activeRows_, active, numObservations_);
    gaussian_->setActiveRows(active);
  }
  void reserveRowsOut() override {
    activeRows_.reserve(numObservations_);
    gaussian_->reserveRowsOut();
  }

  double drawSigma(ext_rng* rng, const double* totalFits,
                   double sigma) override {
    return gaussian_->drawSigma(rng, totalFits, sigma);
  }

  /// Rebuilds the censoring structure from a new status against the observed
  /// times in force: row i's observed time is censorBound_[k] where it is
  /// currently censored and logT_[i] where it is not, since the bound shadows
  /// the observed time the latent overwrites. A row leaving the censored set
  /// takes that time back - data, not a draw - and a row entering it takes it
  /// as its bound. Both index vectors are built into temporaries and swapped
  /// in, so a caller sees the old structure or the new one and never a mix.
  ///
  /// No working-response rebuild: the setResponse that follows does it once
  /// for the pair, and its memcpy supersedes these bounds when the log-times
  /// move too. A null status is the base class's "ignore it" and
  /// leaves the structure exactly as it stands; the all-censored reading of a
  /// null pointer is the CONSTRUCTOR's, where there is no structure to keep.
  void setSurvivalStatus(const double* status) override {
    if (status == nullptr) return;
    std::vector<std::size_t> indices;
    std::vector<double> bounds;
    indices.reserve(censoredIndices_.size());
    bounds.reserve(censorBound_.size());
    // censoredIndices_ is ascending, so one cursor pairs it with the row scan
    std::size_t k = 0;
    for (std::size_t i = 0; i < numObservations_; ++i) {
      bool wasCensored =
        k < censoredIndices_.size() && censoredIndices_[k] == i;
      double observed = wasCensored ? censorBound_[k] : logT_[i];
      if (wasCensored) ++k;
      if (status[i] == 0.0) {
        indices.push_back(i);
        bounds.push_back(observed);
      } else if (wasCensored) {
        logT_[i] = observed;
      }
    }
    censoredIndices_.swap(indices);
    censorBound_.swap(bounds);
  }

  /// Replaces the observed log-times; the censoring structure is whatever
  /// setSurvivalStatus last left, so bounds refresh from the new times and a
  /// censored row holds its new bound, data, until the next sweep draws it.
  void setResponse(const double* logTime, bool updateScale,
                   double* sigmaInOut) override {
    std::memcpy(logT_.data(), logTime, numObservations_ * sizeof(double));
    for (std::size_t k = 0; k < censoredIndices_.size(); ++k)
      censorBound_[k] = logT_[censoredIndices_[k]];
    gaussian_->setResponse(logT_.data(), updateScale, sigmaInOut);
  }

  /// Offset shifts the fit location, not the (offset-independent) log-times, so
  /// the working response is rebuilt from the times in force, drawn ones
  /// included: nothing is drawn and no drawn time moves. A re-derived range
  /// (updateScale) is that of the OBSERVED log-times less the new offset, each
  /// censored row at its censoring time, so every chain lands in the transform
  /// a model created on those times and that offset holds. With no censored
  /// row the times in force are the observed ones and the call is the
  /// Gaussian's own.
  void setOffset(const double* offset, bool updateScale,
                 double* sigmaInOut) override {
    if (!updateScale || censoredIndices_.empty()) {
      gaussian_->setOffset(offset, updateScale, sigmaInOut);
      return;
    }
    std::vector<double> observed(logT_);
    for (std::size_t k = 0; k < censoredIndices_.size(); ++k)
      observed[censoredIndices_[k]] = censorBound_[k];
    gaussian_->setOffset(offset, true, sigmaInOut, observed.data());
  }

  /// Whole-data replacement keeps the censoring structure by index (no new
  /// status is expressible through this signature; the host refuses a public
  /// setData on AFT). Only a length-preserving replacement is coherent; a
  /// shrink drops censored indices that fell off the end.
  void setData(const double* logTime, const double* offset, const double*,
               const double*, const double* active,
               std::size_t numObservations, double* sigmaInOut) override {
    replaceData(logTime, offset, active, numObservations, sigmaInOut, nullptr);
  }
  void setDataInScale(const double* logTime, const double* offset,
                      const double*, const double*,
                      std::size_t numObservations, double* sigmaInOut,
                      double min, double max) override {
    double held[2] = {min, max};
    replaceData(logTime, offset, nullptr, numObservations, sigmaInOut, held);
  }
  /// setData's body, the transform held at \p held where it is not null.
  void replaceData(const double* logTime, const double* offset,
                   const double* active, std::size_t numObservations,
                   double* sigmaInOut, const double* held) {
    logT_.assign(logTime, logTime + numObservations);
    numObservations_ = numObservations;
    resetRowMarks(numObservations);
    activeRows_.clear();  // length-n and n may have changed
    while (!censoredIndices_.empty() &&
           censoredIndices_.back() >= numObservations) {
      censoredIndices_.pop_back();
      censorBound_.pop_back();
    }
    for (std::size_t k = 0; k < censoredIndices_.size(); ++k)
      censorBound_[k] = logT_[censoredIndices_[k]];
    if (held == nullptr)
      gaussian_->setData(logT_.data(), offset, nullptr, nullptr, active,
                         numObservations, sigmaInOut);
    else
      gaussian_->setDataInScale(logT_.data(), offset, nullptr, nullptr,
                                numObservations, sigmaInOut, held[0], held[1]);
  }

  void setSigmaPrior(double sigmaEstimate, double degreesOfFreedom,
                     double rawScale) override {
    gaussian_->setSigmaPrior(sigmaEstimate, degreesOfFreedom, rawScale);
  }

  const double* latents() const override { return logT_.data(); }
  /// The CENSORED rows only: an event row's log-time is observed data, and a
  /// state stored under another status carries a draw there. Restoring it
  /// would lose that datum permanently - refreshLatents walks the censored
  /// indices, so nothing would ever write the row back - and the
  /// log-likelihood would score the fabricated time from then on.
  void restoreLatents(const double* latents) override {
    for (std::size_t k = 0; k < censoredIndices_.size(); ++k)
      logT_[censoredIndices_[k]] = latents[censoredIndices_[k]];
    rebuildWorking();
  }

  void getScale(double& min, double& max) const override {
    gaussian_->getScale(min, max);
  }
  void restoreScale(double min, double max) override {
    gaussian_->restoreScale(min, max);
  }

  /// The contained Gaussian's read over what a re-derivation reads here:
  /// against an incoming offset the OBSERVED log-times, each censored row at
  /// its censoring time (setOffset).
  bool lacksDistinctRowsIn(IncomingVector which,
                           const double* values) const override {
    if (which == IncomingVector::response || censoredIndices_.empty())
      return gaussian_->lacksDistinctRowsIn(which, values);
    std::vector<double> observed(logT_);
    for (std::size_t k = 0; k < censoredIndices_.size(); ++k)
      observed[censoredIndices_[k]] = censorBound_[k];
    return gaussian_->rowsInLackRange(observed.data(), values);
  }

  double initialSigma() const override { return gaussian_->initialSigma(); }
  double fitScale() const override { return gaussian_->fitScale(); }
  double fitShift() const override { return gaussian_->fitShift(); }
  double sigmaScale() const override { return gaussian_->sigmaScale(); }

  /// log density of the observed log event time for an event, log survival
  /// past the log censoring bound for a censored observation, both on the log
  /// scale with mu the original-scale fit and the log-scale residual sd the
  /// row's own sqrt(s^2(x_i)) under a variance surface, the literal
  /// sigma * scale without one. An inactive row is not in the model, so its
  /// entry is NaN.
  void computeLogLikelihood(const double* totalFits, double sigma,
                            std::size_t numObservations,
                            double* out) const override {
    double scale = gaussian_->fitScale();
    double shift = gaussian_->fitShift();
    double sigmaLog = sigma * scale;
    const double* offset = gaussian_->offset();
    for (std::size_t i = 0; i < numObservations; ++i) {
      if (!isActive(i)) {
        out[i] = std::numeric_limits<double>::quiet_NaN();
        continue;
      }
      double mu =
        scale * totalFits[i] + shift + (offset != nullptr ? offset[i] : 0.0);
      double sd = variance_ != nullptr ? std::sqrt(variance_[i]) * scale
                                       : sigmaLog;
      out[i] = ext_dnorm(logT_[i], mu, sd, 1);
    }
    for (std::size_t k = 0; k < censoredIndices_.size(); ++k) {
      std::size_t i = censoredIndices_[k];
      if (!isActive(i)) continue;
      double mu =
        scale * totalFits[i] + shift + (offset != nullptr ? offset[i] : 0.0);
      double sd = variance_ != nullptr ? std::sqrt(variance_[i]) * scale
                                       : sigmaLog;
      // log P(log T > log C) = log upper normal tail
      out[i] = ext_pnorm(censorBound_[k], mu, sd, 0, 1);
    }
  }

private:
  friend struct TestPeer;

  /// Whether row i is in the data set this sweep; true throughout when no
  /// mask is installed.
  bool isActive(std::size_t i) const {
    return activeRows_.empty() || activeRows_[i] != 0.0;
  }

  /// Rebuild the Gaussian working response from the current log-times under the
  /// fixed scale (updateScale = false), the only side effect the redrawn
  /// latents need.
  void rebuildWorking() {
    double unused = 0.0;
    gaussian_->setResponse(logT_.data(), false, &unused);
  }

  std::unique_ptr<GaussianResponse> gaussian_;
  std::size_t numObservations_;
  std::vector<double> logT_;             // log survival times; latent when censored
  std::vector<std::size_t> censoredIndices_;
  std::vector<double> censorBound_;      // log censoring time, per censored index
  std::vector<double> activeRows_;       // the 0/1 mask; empty when none
  // the host's variance surface s^2(x) on the working scale, or null when
  // homoscedastic; borrowed, and re-installed at every reallocation
  const double* variance_ = nullptr;
};

/// Sampled residual degrees of freedom nu on a fixed capped grid under a
/// normalized gamma(2, 0.1) prior. With the mixing precisions
/// lambda_i ~ Gamma(nu/2, nu/2), the log full
/// conditional at grid point nu is
///   n [(nu/2) log(nu/2) - lgamma(nu/2)] + (nu/2)(sumLogLambda - sumLambda)
///     + log p(nu)
/// (the lambda^{-1} density term is constant across the grid, so it drops from
/// the normalized draw). The per-point lgamma and prior constants precompute
/// once, so each draw is O(grid) multiply-adds from the two lambda statistics
/// (the DartPrior idiom). The grid floor of 3 keeps the marginal variance
/// finite.
struct ResidualDfPrior {
  static constexpr std::size_t gridSize = 9;
  static constexpr double grid[gridSize] = {3.0,  4.0,  5.0,  6.0, 8.0,
                                            10.0, 12.0, 15.0, 20.0};
  static constexpr std::size_t medianIndex = 4;  // nu = 8, the cold-start value

  ResidualDfPrior() {
    double priorTotal = 0.0;
    for (std::size_t k = 0; k < gridSize; ++k) {
      double halfNu = 0.5 * grid[k];
      kernel_[k] = halfNu * std::log(halfNu) - misc_logGamma(halfNu);
      logPrior_[k] = grid[k] * std::exp(-0.1 * grid[k]);  // gamma(2, 0.1) kernel
      priorTotal += logPrior_[k];
    }
    for (std::size_t k = 0; k < gridSize; ++k)
      logPrior_[k] = std::log(logPrior_[k] / priorTotal);
  }

  /// Draw a grid index from the full conditional given the informative-row
  /// count and the two lambda sufficient statistics.
  std::size_t drawIndex(ext_rng* rng, double numObservations,
                        double sumLogLambda, double sumLambda) {
    for (std::size_t k = 0; k < gridSize; ++k)
      weight_[k] = numObservations * kernel_[k] +
                   0.5 * grid[k] * (sumLogLambda - sumLambda) + logPrior_[k];
    return drawFromLogWeights(rng, weight_.data(), gridSize);
  }

  /// The prior's normalized log weights over the grid, the gamma(2, 0.1)
  /// kernel; a draw from the prior alone reads these.
  const std::array<double, gridSize>& logPriorWeights() const {
    return logPrior_;
  }

  /// drawIndex over rows of counts m_i, each row's precision Lambda_i the sum
  /// of its m_i copies' mixing precisions: the count is sum m_i, the first
  /// statistic sum m_i log Lambda_i, the second sum Lambda_i, and the
  /// per-point term the collapse of the copies onto their sum leaves,
  /// sum_i [m_i lgamma((nu + 1)/2) - lgamma(m_i (nu + 1)/2)] over the rows
  /// with m_i > 0 (countConstants). At every m_i = 1 the term is 0 and the
  /// draw is drawIndex's.
  std::size_t drawIndexForCounts(ext_rng* rng, double sumCounts,
                                 double sumCountLogLambda, double sumLambda,
                                 const double* countConstants) {
    for (std::size_t k = 0; k < gridSize; ++k)
      weight_[k] = sumCounts * kernel_[k] +
                   0.5 * grid[k] * (sumCountLogLambda - sumLambda) +
                   logPrior_[k] + countConstants[k];
    return drawFromLogWeights(rng, weight_.data(), gridSize);
  }

  /// The per-point term drawIndexForCounts adds, into \p out (gridSize
  /// values), over the \p n counts \p counts at the rows \p in marks
  /// (nonzero), each of which must hold a positive count: a zero count's term
  /// is -lgamma(0), infinite.
  static void countConstants(const double* counts, const unsigned char* in,
                             std::size_t n, double* out) {
    for (std::size_t k = 0; k < gridSize; ++k) {
      double halfShape = 0.5 * (grid[k] + 1.0);
      double lgammaHalfShape = misc_logGamma(halfShape);
      double total = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        if (in[i] == 0) continue;
        double m = counts != nullptr ? counts[i] : 1.0;
        total += m * lgammaHalfShape - misc_logGamma(m * halfShape);
      }
      out[k] = total;
    }
  }

private:
  std::array<double, gridSize> kernel_;
  std::array<double, gridSize> logPrior_;
  std::array<double, gridSize> weight_;
};

/// Student-t continuous errors by the Gaussian scale-mixture augmentation:
/// sqrt(w_i) r_i / sigma ~ t_nu comes from
///   r_i | lambda_i ~ N(0, sigma^2 / (w_i lambda_i)), lambda_i ~ Gamma(nu/2, nu/2),
/// so a contained GaussianResponse over the same rescaled response sees the
/// composite precision c_i = w_i lambda_i through setWeights,
/// and both its node statistics and its conjugate sigma draw are exact under
/// the mixture with no GaussianResponse edit. refreshLatents redraws lambda
/// each sweep, as logistic redraws its omega, and in grid mode draws nu
/// afterward; fixed mode holds nu. Only computeLogLikelihood overrides, to the
/// marginal t density; latents() exposes lambda for the state block. A zero
/// user weight gives c_i = 0, dropping the row from the sigma df and the nu
/// statistics. sigma is the CONDITIONAL scale (marginal variance
/// sigma^2 nu/(nu - 2)).
///
/// Under frequency weights a row of weight w_i is w_i copies whose mixing
/// precisions the Gaussian part reads only through their sum, so the latent
/// is that sum Lambda_i ~ Gamma(w_i (nu + 1)/2, rate (nu + r_i^2 / sigma^2)/2),
/// the composite c_i = Lambda_i a_i, the contained Gaussian counting w_i
/// observations at the row, and nu drawn from the copies' statistics
/// (ResidualDfPrior::drawIndexForCounts).
class TResponse final : public ResponseModel {
public:
  static constexpr ResponseFacts facts{
    .kind = ResponseKind::studentT,
    .hasResidualScale = true,
    .carriesResidualDf = true,
    .admitsSinglePrecision = true,
    .units = ResponseUnits::range,
    .latentScale = LatentScale::fromResponse,
    .latent = Augmentation::gammaMixture,
    .weights = WeightsMeaning::precisionOrFrequency,
    .support = ResponseSupport::real};

  /// residualDf > 0 fixes nu there; a non-positive or non-finite residualDf
  /// estimates nu on the grid, cold-started at its median. offset and weights
  /// may be null, and so may \p active, the 0/1 mask in force from the start
  /// (GaussianResponse).
  TResponse(const double* y, const double* offset, const double* weights,
            std::size_t numObservations, double sigmaEstimate, double sigmaDf,
            double sigmaRawScale, double residualDf,
            WeightsReading reading = WeightsReading::precision,
            const double* active = nullptr)
    : y_(y), userWeights_(weights), numObservations_(numObservations),
      reading_(reading), estimateNu_(!(residualDf > 0.0)),
      nu_(estimateNu_ ? ResidualDfPrior::grid[ResidualDfPrior::medianIndex]
                      : residualDf) {
    copyOrClear(activeRows_, active, numObservations_);
    markInformative();
    startLatents();
    resetRowMarks(numObservations);
    composite_.resize(numObservations);
    for (std::size_t i = 0; i < numObservations; ++i)
      composite_[i] = informative_[i] == 0 ? 0.0
                    : frequency()          ? lambda_[i]
                    : userWeights_ != nullptr ? userWeights_[i] : 1.0;
    // the cold composite is the user weights of the rows in, so the range read
    // here is by membership; once it carries lambda the Gaussian reads the
    // marks instead
    gaussian_ = std::make_unique<GaussianResponse>(
      y, offset, composite_.data(), numObservations, sigmaEstimate, sigmaDf,
      sigmaRawScale, reading);
    gaussian_->setMembership(informative_.data());
    gaussian_->setCounts(userWeights_);
    if (frequency()) recompose();
  }

  double* workingResponse() override { return gaussian_->workingResponse(); }
  const double* workingWeights() const override {
    return gaussian_->workingWeights();
  }
  double caseWeight(std::size_t i) const override {
    if (!activeRows_.empty() && activeRows_[i] == 0.0) return 0.0;
    return userWeights_ != nullptr ? userWeights_[i] : 1.0;
  }
  const double* offset() const override { return gaussian_->offset(); }

  /// Draw each lambda_i from its conjugate Gamma((nu + 1)/2, scale) with
  /// scale = 2 / (nu + w_i r_i^2 / sigma^2) over the internal residual
  /// r_i = z_i - f_i, compose c_i = w_i lambda_i, draw nu from the two
  /// informative-row lambda statistics (grid mode), then hand the composite to
  /// the Gaussian so its weights and sigma draw see the mixture.
  void refreshLatents(ext_rng* rng, const double* totalFits,
                      double sigma) override {
    if (frequency()) {
      refreshCountedLatents(rng, totalFits, sigma);
      return;
    }
    const double* z = gaussian_->workingResponse();
    double sigmaSq = sigma * sigma;
    double shape = 0.5 * (nu_ + 1.0);
    LogProductSum<1> logLambda;
    double sumLambda = 0.0, numInformative = 0.0;
    for (std::size_t i = 0; i < numObservations_; ++i) {
      double w = userWeights_ != nullptr ? userWeights_[i] : 1.0;
      double a = activeRows_.empty() ? 1.0 : activeRows_[i];
      double r = z[i] - totalFits[i];
      // lambda is drawn for EVERY row: the mask annihilates its value through
      // the composite rather than suppressing the draw, so the variates a
      // sweep consumes do not depend on the mask. A row out of the likelihood
      // holds a lambda nothing reads, and is drawn here again at the first
      // sweep after a setter brings it back in, before anything reads it
      double lambda =
        ext_rng_simulateGamma(rng, shape, 2.0 / (nu_ + w * r * r / sigmaSq));
      lambda_[i] = lambda;
      // a row out keeps its mark, as on every family
      if (w * a > 0.0) clearRowMark(i);
      composite_[i] = w * lambda * a;
      // the nu statistics read the COMPOSED weight, so an inactive row leaves
      // them exactly as a zero user weight does
      if (w * a > 0.0) {
        logLambda.add({lambda}, 1.0);
        sumLambda += lambda;
        numInformative += 1.0;
      }
    }
    if (estimateNu_) {
      const double sumLog = logLambda.total()[0];
      const std::size_t index =
        nuPrior_.drawIndex(rng, numInformative, sumLog, sumLambda);
      nu_ = ResidualDfPrior::grid[index];
    }
    gaussian_->setWeights(composite_.data());
  }

  double drawSigma(ext_rng* rng, const double* totalFits,
                   double sigma) override {
    return gaussian_->drawSigma(rng, totalFits, sigma);
  }

  /// lambda and nu are kept, the composite with them; the next sweep draws
  /// both from the new residuals.
  void setResponse(const double* y, bool updateScale,
                   double* sigmaInOut) override {
    y_ = y;
    gaussian_->setResponse(y, updateScale, sigmaInOut);
  }

  void setOffset(const double* offset, bool updateScale,
                 double* sigmaInOut) override {
    gaussian_->setOffset(offset, updateScale, sigmaInOut);
  }

  void setData(const double* y, const double* offset, const double* weights,
               const double*, const double* active,
               std::size_t numObservations, double* sigmaInOut) override {
    replaceData(y, offset, weights, active, numObservations, sigmaInOut,
                nullptr);
  }
  void setDataInScale(const double* y, const double* offset,
                      const double* weights, const double*,
                      std::size_t numObservations, double* sigmaInOut,
                      double min, double max) override {
    double held[2] = {min, max};
    replaceData(y, offset, weights, nullptr, numObservations, sigmaInOut,
                held);
  }
  /// setData's body, the transform held at \p held where it is not null.
  /// lambda starts at 1 as at creation, rows possibly differing in number;
  /// nu is kept.
  void replaceData(const double* y, const double* offset,
                   const double* weights, const double* active,
                   std::size_t numObservations, double* sigmaInOut,
                   const double* held) {
    y_ = y;
    userWeights_ = weights;
    numObservations_ = numObservations;
    // the mask in force is length-n and n may have changed; the new rows' is
    // held in the marks, which the Gaussian reads its range by, and dropped
    copyOrClear(activeRows_, active, numObservations_);
    markInformative();
    composite_.assign(numObservations, 0.0);
    gaussian_->setMembership(informative_.data());  // the marks may have moved
    gaussian_->setCounts(weights);
    if (held == nullptr)
      gaussian_->setData(y, offset, weights, nullptr, nullptr, numObservations,
                         sigmaInOut);
    else
      gaussian_->setDataInScale(y, offset, weights, nullptr, numObservations,
                                sigmaInOut, held[0], held[1]);
    if (active != nullptr) {
      activeRows_.clear();
      markInformative();
    }
    startLatents();
    resetRowMarks(numObservations);
    recompose();
  }

  /// The membership marks and the composite are rebuilt under the new
  /// weights; every lambda is kept, the next sweep drawing them all.
  void setWeights(const double* weights) override {
    userWeights_ = weights;
    markInformative();
    gaussian_->setCounts(weights);
    recompose();
  }

  /// The mask joins the mixture composite, c_i = w_i lambda_i a_i, so the
  /// contained Gaussian inherits it through the pointer it is already handed -
  /// node statistics, sigma df and all. The lambda draw itself continues at
  /// every row; refreshLatents states why.
  void setActiveRows(const double* active) override {
    copyOrClear(activeRows_, active, numObservations_);
    markInformative();
    recompose();
  }
  void reserveRowsOut() override {
    activeRows_.reserve(numObservations_);
    gaussian_->reserveRowsOut();
  }

  void setSigmaPrior(double sigmaEstimate, double degreesOfFreedom,
                     double rawScale) override {
    gaussian_->setSigmaPrior(sigmaEstimate, degreesOfFreedom, rawScale);
  }

  const double* latents() const override { return lambda_.data(); }
  bool canHoldLatents(const double* latents,
                      std::size_t numObservations) const override {
    return allPositiveAndFinite(latents, numObservations);
  }
  void restoreLatents(const double* latents) override {
    std::memcpy(lambda_.data(), latents, numObservations_ * sizeof(double));
    recompose();
  }

  /// The current residual df and whether it is sampled; restoreResidualDf
  /// reinstalls a stored nu, a grid value. The state block serializes nu only
  /// where it is drawn.
  bool drawsResidualDf() const override { return estimateNu_; }
  double residualDf() const override { return nu_; }
  void restoreResidualDf(double nu) override { nu_ = nu; }
  /// The mixing precisions stay: they are redrawn given nu at the next sweep.
  void installResidualDf(double residualDf) override {
    estimateNu_ = !(residualDf > 0.0);
    if (!estimateNu_) nu_ = residualDf;
  }

  void getScale(double& min, double& max) const override {
    gaussian_->getScale(min, max);
  }
  void restoreScale(double min, double max) override {
    gaussian_->restoreScale(min, max);
  }

  /// The contained Gaussian's read, which counts the rows in by the marks
  /// handed to it (w_i a_i > 0), never by the composite it is served: a row
  /// whose w_i lambda_i underflows is still in the likelihood.
  bool lacksDistinctRowsIn(IncomingVector which,
                           const double* values) const override {
    return gaussian_->lacksDistinctRowsIn(which, values);
  }

  double initialSigma() const override { return gaussian_->initialSigma(); }
  double fitScale() const override { return gaussian_->fitScale(); }
  double fitShift() const override { return gaussian_->fitShift(); }
  double sigmaScale() const override { return gaussian_->sigmaScale(); }

  /// Marginal density of the observed response: a location-scale t_nu with
  /// original-scale location mu = fit (offset carried) and scale
  /// s_i = sigma range_ / sqrt(w_i), so log p = log dt((y - mu)/s_i, nu) - log s_i.
  /// Under frequency the row is w_i observations at scale sigma range_, its
  /// entry w_i times one observation's log density.
  void computeLogLikelihood(const double* totalFits, double sigma,
                            std::size_t numObservations,
                            double* out) const override {
    double scale = gaussian_->fitScale();
    double shift = gaussian_->fitShift();
    double sigmaOriginal = sigma * scale;
    const double* offset = gaussian_->offset();
    misc::StudentTLogDensity tLogDensity(nu_);
    for (std::size_t i = 0; i < numObservations; ++i) {
      // lambda is positive, so the composite vanishes exactly when the user
      // weight or the mask does: not in the model, hence NaN
      if ((userWeights_ != nullptr && userWeights_[i] == 0.0) ||
          (!activeRows_.empty() && activeRows_[i] == 0.0)) {
        out[i] = std::numeric_limits<double>::quiet_NaN();
        continue;
      }
      double mu = scale * totalFits[i] + shift +
                  (offset != nullptr ? offset[i] : 0.0);
      if (frequency()) {
        double logDensity = tLogDensity((y_[i] - mu) / sigmaOriginal) -
                            std::log(sigmaOriginal);
        out[i] = userWeights_ != nullptr ? userWeights_[i] * logDensity
                                         : logDensity;
        continue;
      }
      double sd = userWeights_ != nullptr
                    ? sigmaOriginal / std::sqrt(userWeights_[i])
                    : sigmaOriginal;
      out[i] = tLogDensity((y_[i] - mu) / sd) - std::log(sd);
    }
  }

private:
  /// Whether row i is in the likelihood under the weights and mask in force:
  /// a positive composed weight w_i a_i.
  bool isInformative(std::size_t i) const {
    return (userWeights_ != nullptr ? userWeights_[i] : 1.0) *
             (activeRows_.empty() ? 1.0 : activeRows_[i]) > 0.0;
  }
  /// Also rebuilds, under frequency, the nu step's per-point constant over
  /// the rows the marks name, which depends on the weights and the mask alone.
  void markInformative() {
    informative_.resize(numObservations_);
    for (std::size_t i = 0; i < numObservations_; ++i)
      informative_[i] = isInformative(i) ? 1 : 0;
    if (frequency())
      ResidualDfPrior::countConstants(userWeights_, informative_.data(),
                                      numObservations_, countConstants_.data());
  }

  bool frequency() const { return reading_ == WeightsReading::frequency; }

  /// The creation start of every latent, which must be positive: lambda_i = 1,
  /// and under frequency the sum of w_i unit precisions, w_i, at a row in.
  void startLatents() {
    lambda_.assign(numObservations_, 1.0);
    if (!frequency() || userWeights_ == nullptr) return;
    for (std::size_t i = 0; i < numObservations_; ++i)
      if (informative_[i] != 0) lambda_[i] = userWeights_[i];
  }

  /// c_i = w_i lambda_i a_i, then hand the composite to the contained Gaussian
  /// so its weights, node statistics, and sigma draw all see the mixture.
  /// Under frequency lambda_i is the row's whole precision, so c_i =
  /// Lambda_i at a row in and 0 at a row out.
  void recompose() {
    if (frequency()) {
      for (std::size_t i = 0; i < numObservations_; ++i)
        composite_[i] = informative_[i] != 0 ? lambda_[i] : 0.0;
    } else {
      for (std::size_t i = 0; i < numObservations_; ++i)
        composite_[i] =
          (userWeights_ != nullptr ? userWeights_[i] : 1.0) * lambda_[i] *
          (activeRows_.empty() ? 1.0 : activeRows_[i]);
    }
    gaussian_->setWeights(composite_.data());
  }

  /// refreshLatents under frequency. A row in of count w_i draws the sum of
  /// its copies' precisions, Gamma(w_i (nu + 1)/2, 2 / (nu + r_i^2 / sigma^2));
  /// a row out, by weight or mask, draws one observation's, so the variates
  /// it consumes are those of a row of weight 0 whatever its weight. Only the
  /// rows in enter the composite and the nu statistics.
  void refreshCountedLatents(ext_rng* rng, const double* totalFits,
                             double sigma) {
    const double* z = gaussian_->workingResponse();
    double sigmaSq = sigma * sigma;
    double shape = 0.5 * (nu_ + 1.0);
    LogProductSum<1> logLambda;
    double sumLambda = 0.0, sumCounts = 0.0;
    for (std::size_t i = 0; i < numObservations_; ++i) {
      bool in = informative_[i] != 0;
      double m = in && userWeights_ != nullptr ? userWeights_[i] : 1.0;
      double r = z[i] - totalFits[i];
      double lambda =
        ext_rng_simulateGamma(rng, m * shape, 2.0 / (nu_ + r * r / sigmaSq));
      lambda_[i] = lambda;
      if (in) clearRowMark(i);
      composite_[i] = in ? lambda : 0.0;
      if (in) {
        logLambda.add({lambda}, m);
        sumLambda += lambda;
        sumCounts += m;
      }
    }
    if (estimateNu_) {
      const double sumLog = logLambda.total()[0];
      const std::size_t index = nuPrior_.drawIndexForCounts(
        rng,
        sumCounts,
        sumLog,
        sumLambda,
        countConstants_.data()
      );
      nu_ = ResidualDfPrior::grid[index];
    }
    gaussian_->setWeights(composite_.data());
  }

  const double* y_;
  const double* userWeights_;
  std::size_t numObservations_;
  WeightsReading reading_;
  bool estimateNu_;
  double nu_;
  std::unique_ptr<GaussianResponse> gaussian_;
  std::vector<double> lambda_;      // per-observation mixing precisions
  std::vector<double> activeRows_;  // the 0/1 mask; empty when none
  std::vector<double> composite_;   // c_i = w_i lambda_i a_i, the Gaussian's weights
  std::vector<unsigned char> informative_;  // w_i a_i > 0, the Gaussian's marks
  ResidualDfPrior nuPrior_;         // grid machinery, used only when estimating
  // under frequency the nu step's per-point constant over the rows in
  // (ResidualDfPrior::countConstants); unread under precision
  std::array<double, ResidualDfPrior::gridSize> countConstants_{};
};

/// Sampled negative-binomial shape r on a capped positive-integer grid
/// under a normalized gamma(2, 0.1) prior. This is the r-update seam: a grid
/// full conditional today, a slice or Metropolis step for a real r later, with
/// integrality assumed only inside it. r is drawn given the log means
/// eta_i = log mu_i, collapsed over the Polya-Gamma latents, so the log full
/// conditional at grid point r_k is, dropping r-free terms,
///   K_k - sum_i (y_i + r_k) log(1 + mu_i / r_k) + log p(r_k),
///   K_k = sum_c n_c [lgamma(c + r_k) - lgamma(r_k)] - Y log r_k,
/// over the count histogram n_c, with Y = sum_i y_i. K_k derives ONLY from the
/// counts, so it precomputes once per response (computeKernel); each sweep is
/// one exp per row and, over the grid, a few products a row (LogProductSum).
/// The grid is dense where overdispersion matters and sparse toward the
/// Poisson-like cap at r = 50.
struct NBShapePrior {
  static constexpr std::size_t gridSize = 13;
  static constexpr double grid[gridSize] = {1.0,  2.0,  3.0,  4.0,  5.0,
                                            6.0,  8.0,  10.0, 12.0, 15.0,
                                            20.0, 30.0, 50.0};
  static constexpr std::size_t medianIndex = 6;  // r = 8, the cold-start value

  NBShapePrior() {
    double priorTotal = 0.0;
    for (std::size_t k = 0; k < gridSize; ++k) {
      kernel_[k] = 0.0;
      logPrior_[k] = grid[k] * std::exp(-0.1 * grid[k]);  // gamma(2, 0.1) kernel
      priorTotal += logPrior_[k];
    }
    for (std::size_t k = 0; k < gridSize; ++k)
      logPrior_[k] = std::log(logPrior_[k] / priorTotal);
  }

  /// Room for the histogram of \p y whichever of its rows are read.
  void reserveCounts(const double* y, std::size_t numObservations) {
    double largest = 0.0;
    for (std::size_t i = 0; i < numObservations; ++i)
      largest = std::max(largest, y[i]);
    histogram_.reserve(static_cast<std::size_t>(std::lround(largest)) + 1);
  }

  /// Precompute the count-only kernel K_k from the response: tally the
  /// integer-count histogram n_c, then K_k = sum_c n_c [lgamma(c + r_k) -
  /// lgamma(r_k)] - Y log r_k. Called at construction and whenever y changes
  /// (setResponse/setData). A non-null active restricts BOTH passes to the rows
  /// in the data set, so the kernel is the retained subsample's; that makes an
  /// active-row mask change a rebuild, at O(n + maxCount * gridSize). A
  /// non-null \p counts reads row i as counts[i] identical rows: the histogram
  /// adds the count and Y the count times y. It allocates nothing where
  /// reserveCounts or an earlier call was given the same y, whichever rows
  /// either read, and nothing is written before what it does allocate.
  void computeKernel(const double* y, std::size_t numObservations,
                     const double* active = nullptr,
                     const double* counts = nullptr) {
    reserveCounts(y, numObservations);
    std::size_t maxCount = 0;
    double total = 0.0;
    for (std::size_t i = 0; i < numObservations; ++i) {
      if (active != nullptr && active[i] == 0.0) continue;
      std::size_t c = static_cast<std::size_t>(std::lround(y[i]));
      if (c > maxCount) maxCount = c;
      total += counts != nullptr ? counts[i] * y[i] : y[i];
    }
    histogram_.assign(maxCount + 1, 0.0);
    for (std::size_t i = 0; i < numObservations; ++i) {
      if (active != nullptr && active[i] == 0.0) continue;
      histogram_[static_cast<std::size_t>(std::lround(y[i]))] +=
        counts != nullptr ? counts[i] : 1.0;
    }
    for (std::size_t k = 0; k < gridSize; ++k) {
      double lgammaR = misc_logGamma(grid[k]);
      double L = 0.0;
      for (std::size_t c = 0; c <= maxCount; ++c)
        if (histogram_[c] != 0.0)
          L += histogram_[c] *
               (misc_logGamma(static_cast<double>(c) + grid[k]) - lgammaR);
      kernel_[k] = L - total * std::log(grid[k]);
    }
  }

  /// Draw a grid index from the discrete full conditional given the log means
  /// eta_i = fits_i + shift + offset_i (offset may be null) over the rows
  /// active marks (null: all), a row's term times its count where \p counts
  /// is not null. The rows' sum is taken in two, sum_i w_i y_i log(1 + mu_i /
  /// r) and r sum_i w_i log(1 + mu_i / r), so that both multiply by whole
  /// numbers.
  std::size_t drawIndex(ext_rng* rng, const double* y, const double* fits,
                        const double* offset, double shift,
                        std::size_t numObservations,
                        const double* active = nullptr,
                        const double* counts = nullptr) {
    typename GridSum::Lanes inverseGrid{}, factors;
    for (std::size_t k = 0; k < gridSize; ++k)
      inverseGrid[k] = 1.0 / grid[k];
    GridSum overCounts, overRows;
    for (std::size_t i = 0; i < numObservations; ++i) {
      if (active != nullptr && active[i] == 0.0) continue;
      const double mean =
        std::exp(fits[i] + shift + (offset != nullptr ? offset[i] : 0.0));
      for (std::size_t k = 0; k < factors.size(); ++k)
        factors[k] = 1.0 + mean * inverseGrid[k];
      const double weight = counts != nullptr ? counts[i] : 1.0;
      overCounts.add(factors, weight * y[i]);
      overRows.add(factors, weight);
    }
    const typename GridSum::Lanes countSum = overCounts.total(),
                                  rowSum = overRows.total();
    for (std::size_t k = 0; k < gridSize; ++k)
      weight_[k] =
        kernel_[k] + logPrior_[k] - (countSum[k] + grid[k] * rowSum[k]);
    return drawFromLogWeights(rng, weight_.data(), gridSize);
  }

  /// The prior's normalized log weights over the grid, the gamma(2, 0.1)
  /// kernel; a draw from the prior alone reads these.
  const std::array<double, gridSize>& logPriorWeights() const {
    return logPrior_;
  }

private:
  friend struct TestPeer;
  using GridSum = LogProductSum<gridSize>;

  std::array<double, gridSize> kernel_;
  std::vector<double> histogram_;  // computeKernel's tally of the counts
  std::array<double, gridSize> logPrior_;
  std::array<double, gridSize> weight_;
};

/// Negative-binomial counts by the Polya-Gamma augmentation (Polson-Scott-Windle
/// 2013; Zhou-Li-Dunson-Carin 2012) on a log-mean link: the forest fits
/// eta_i = f(x_i) + c + offset_i = log E[y_i], the count distribution
/// is y_i ~ NB(r, p_i) with p_i = mu_i / (mu_i + r), so the offset is a
/// log-exposure. In log-odds terms psi_i = eta_i - log r and
/// omega_i ~ PG(y_i + r, psi_i) (integer shape while r is integer-valued),
/// kappa_i = (y_i - r)/2, working response z_i = kappa_i/omega_i - a_i under
/// per-sweep precisions omega_i with the anchor a_i = offset_i + c - log r;
/// sigma is fixed at 1.
///
/// c is the response transform: log(max(sum y, 1/2) / sum exp(offset)), the
/// intercept of the Poisson model with offset, over the rows in at creation.
/// A later mask does not move it; a re-derivation under one reads the rows it
/// keeps (deriveShift). It is fitShift, so reported fits and the leaf prior's
/// center carry it; fitScale stays 1. The state block stores it as
/// (c, c + 1), which decodes exactly; a state whose pair is not increasing is
/// not from this model.
///
/// r is a positive integer, fixed (user-supplied) or estimated on the capped
/// grid given the means (NBShapePrior), which is orthogonal to them in the
/// Fisher information, so a move of r costs nothing through the mean.
/// latents() exposes the omega draws.
///
/// Weights are observation counts (an exposure belongs in the offset): a row
/// of count w is w identical rows, so omega_i ~ PG(w_i (y_i + r), psi_i), the
/// sum of the copies' draws, kappa_i = w_i (y_i - r)/2, the r step's per-row
/// term and count histogram take w_i, and c is the weighted center. A row of
/// count 0 is out of the likelihood, composed with the mask: its draw is
/// skipped and its precision served as 0, its omega positive and finite.
///
/// Whenever c, r or the offset change without an omega draw the working
/// response is REBUILT from omega through the one expression the draw uses,
/// never shifted by a delta, so every path to a given state is bitwise the
/// same.
class NBResponse final : public ResponseModel {
public:
  static constexpr ResponseFacts facts{
    .kind = ResponseKind::nbinom,
    .carriesShape = true,
    .units = ResponseUnits::countShift,
    .latentScale = LatentScale::notStated,
    .latent = Augmentation::polyaGamma,
    .weights = WeightsMeaning::counts,
    .support = ResponseSupport::count};

  /// shape > 0 fixes r there (an integer; the host validates integrality);
  /// a non-positive shape estimates r on the grid, cold-started at its
  /// median. offset may be null, and weights, whole counts the host
  /// validates, null for one row each, and \p active, the 0/1 mask in force
  /// from the start, copied, null for none.
  NBResponse(const double* y, const double* offset,
             std::size_t numObservations, double shape,
             const double* weights = nullptr, const double* active = nullptr)
    : y_(y), offset_(offset), weights_(weights),
      numObservations_(numObservations), estimateR_(!(shape > 0.0)),
      r_(estimateR_ ? NBShapePrior::grid[NBShapePrior::medianIndex]
                    : shape),
      logR_(std::log(r_)), shift_(0.0) {
    omega_.resize(numObservations);
    working_.resize(numObservations);
    copyOrClear(activeRows_, active, numObservations_);
    resetRowMarks(numObservations);
    composeRowsIn();
    shift_ = deriveShift();
    rPrior_.computeKernel(y, numObservations, rowsInPointer(), weights_);
    coldStart();
  }

  double* workingResponse() override { return working_.data(); }
  /// The Polya-Gamma draws, or a_i omega_i from a separate composite while a
  /// mask or a count of 0 leaves a row out; as for logistic, the zero never
  /// enters omega_ itself.
  const double* workingWeights() const override {
    return rowsIn_.empty() ? omega_.data() : composite_.data();
  }
  double caseWeight(std::size_t i) const override {
    if (!isActive(i)) return 0.0;
    return weights_ != nullptr ? weights_[i] : 1.0;
  }
  const double* offset() const override { return offset_; }

  /// Per sweep, as a two-block Gibbs step: (1) r from its grid full
  /// conditional given the log means, COLLAPSED over omega (it never reads the
  /// omega draws); then (2) omega_i ~ PG(y_i + r_new, psi_i) at the NEW r and
  /// (3) the working response rebuilt with r_new. Together (1)-(3) draw
  /// (r, omega) jointly given the trees. The reverse order is not invariant -
  /// the trees would consume an omega whose shape carries the stale r. sigma
  /// is ignored (fixed at 1). Fixed-r mode skips step (1) and draws no
  /// shape variate. Under a mask the r step is the subsample's.
  ///
  /// A cancel polled inside the omega draws throws RefreshCanceled. At a
  /// fixed r every row then holds this sweep's draw or the previous one, a
  /// valid Gibbs step since the rows are conditionally independent given r and
  /// the fits. A drawn r is not: it was drawn collapsed over omega, so a row
  /// left at its previous omega would pair a draw at the old r with the new
  /// one. The refresh is put back whole instead - r, every omega and every
  /// row mark as they were, the working response rebuilt from them - which is
  /// the state ahead of the refresh, the sweep stopping before any tree of it
  /// is drawn. A forced draw's refusal puts it back the same way. Each row is
  /// drawn by PolyaGammaRows' rule at shape w (y + r), every row marked on a
  /// sweep whose r moved: r's draw never reads omega, so a row's omega is a
  /// draw from its conditional only at the r it was drawn at, and a step from
  /// it at another r would not keep the joint distribution of (r, omega).
  void refreshLatents(ext_rng* rng, const double* totalFits, double) override {
    if (!estimateR_) {
      drawOmega(rng, totalFits);
      return;
    }
    double previousR = r_;
    setShape(NBShapePrior::grid[rPrior_.drawIndex(
      rng, y_, totalFits, offset_, shift_, numObservations_,
      rowsInPointer(), weights_)]);
    previousOmega_.assign(omega_.begin(), omega_.end());
    previousMarks_ = rowMarks();
    if (r_ != previousR) markEveryRow();
    try {
      drawOmega(rng, totalFits);
    } catch (...) {
      omega_.swap(previousOmega_);
      restoreRowMarks(previousMarks_);
      setShape(previousR);
      rebuildWorking();
      recompose();
      throw;
    }
  }

  /// Beyond the logistic composition, the shape block is the subsample's:
  /// the count kernel is REBUILT over the active rows here, which is the
  /// channel's one per-install cost. The shift c is held where it was.
  void setActiveRows(const double* active) override {
    copyOrClear(activeRows_, active, numObservations_);
    composeRowsIn();
    rPrior_.computeKernel(y_, numObservations_, rowsInPointer(), weights_);
  }
  void reserveRowsOut() override {
    activeRows_.reserve(numObservations_);
    rowsIn_.reserve(numObservations_);
    composite_.reserve(numObservations_);
  }

  /// New counts: the rows they leave out recomposed, the count kernel rebuilt
  /// and the working response rebuilt from omega under them; c is held, as at
  /// a mask change, and r and omega stand. The next sweep draws omega as
  /// PG(w (y + r), psi) under these before the trees read it.
  void setWeights(const double* weights) override {
    weights_ = weights;
    composeRowsIn();
    rPrior_.computeKernel(y_, numObservations_, rowsInPointer(), weights_);
    rebuildWorking();
  }

  double drawSigma(ext_rng*, const double*, double sigma) override {
    return sigma;
  }

  /// Embedded-Gibbs y swap: keep r and omega, re-anchor c to the new counts
  /// when updateScale, recompute the count kernel, and rebuild the working
  /// response; the next sweep draws r and then omega under the new counts.
  void reserveResponse(const double* y) override {
    rPrior_.reserveCounts(y, numObservations_);
  }
  /// The kernel, whose count histogram can fail to allocate, comes before c
  /// moves: the chain restates its saved draws by how far c did, so a c moved
  /// by a failed call would leave them behind when the call is made again.
  void setResponse(const double* y, bool updateScale, double*) override {
    y_ = y;
    rPrior_.computeKernel(y, numObservations_, rowsInPointer(), weights_);
    if (updateScale) shift_ = deriveShift();
    rebuildWorking();
  }

  /// omega stands; c is re-anchored to the new offset when updateScale, and
  /// the working response is rebuilt under the new anchor.
  void setOffset(const double* offset, bool updateScale, double*) override {
    offset_ = offset;
    if (updateScale) shift_ = deriveShift();
    rebuildWorking();
  }

  /// Data swap: re-anchor c, keep r and rebuild the kernel. At an unchanged
  /// row count each row keeps its omega, at another count every row starts
  /// as at creation, at its PG(w (y + r), 0) mean; the next sweep's draw
  /// replaces it.
  void setData(const double* y, const double* offset, const double* weights,
               const double*, const double* active,
               std::size_t numObservations, double*) override {
    replaceData(y, offset, weights, active, numObservations, nullptr);
  }
  void setDataInScale(const double* y, const double* offset,
                      const double* weights, const double*,
                      std::size_t numObservations, double*, double min,
                      double) override {
    replaceData(y, offset, weights, nullptr, numObservations, &min);
  }
  /// setData's body, the center held at *\p held where it is not null.
  void replaceData(const double* y, const double* offset,
                   const double* weights, const double* active,
                   std::size_t numObservations, const double* held) {
    const bool keepLatents = numObservations == numObservations_;
    y_ = y;
    offset_ = offset;
    weights_ = weights;
    numObservations_ = numObservations;
    omega_.resize(numObservations);
    working_.resize(numObservations);
    resetRowMarks(numObservations);
    // the mask in force is length-n and n may have changed; the new rows' is
    // held for the read of c and dropped
    copyOrClear(activeRows_, active, numObservations_);
    composeRowsIn();
    shift_ = held != nullptr ? *held : deriveShift();
    if (active != nullptr) {
      activeRows_.clear();
      composeRowsIn();
    }
    rPrior_.computeKernel(y, numObservations, rowsInPointer(), weights_);
    if (keepLatents) rebuildWorking();
    else coldStart();
  }

  const double* latents() const override { return omega_.data(); }
  PolyaGammaRows* polyaGammaRows() override { return &polyaGammaRows_; }
  const PolyaGammaRows* polyaGammaRows() const override {
    return &polyaGammaRows_;
  }
  /// Row i's Polya-Gamma shape at the r in force: w_i (y_i + r).
  double polyaGammaShape(std::size_t i) const override {
    double shape = y_[i] + r_;
    if (weights_ != nullptr) shape *= weights_[i];
    return shape;
  }
  bool canHoldLatents(const double* latents,
                      std::size_t numObservations) const override {
    return allPositiveAndFinite(latents, numObservations);
  }

  /// Rebuild the working response from the restored omega AND the current r
  /// and c. RESTORE CONTRACT: restoreShape and restoreScale MUST run
  /// before this, since the rebuild reads both.
  void restoreLatents(const double* latents) override {
    std::memcpy(omega_.data(), latents, numObservations_ * sizeof(double));
    rebuildWorking();
    recompose();
  }

  /// The shift c as (c, c + 1): min decodes it exactly, and the pair is
  /// increasing, which is what marks a state of this model.
  void getScale(double& min, double& max) const override {
    min = shift_;
    max = shift_ + 1.0;
  }
  void restoreScale(double min, double) override {
    shift_ = min;
    rebuildWorking();
  }

  double fitShift() const override { return shift_; }

  /// The shape r for the by-name "shape" state block: getState reads
  /// shape() where r is drawn, stateIsValid refuses a non-finite or
  /// non-positive r there, and setState restoreShape()s it BEFORE
  /// restoreLatents (the restore contract above).
  bool drawsShape() const override { return estimateR_; }
  double shape() const override { return r_; }
  void restoreShape(double shape) override {
    setShape(shape);
  }
  /// A new r in force keeps omega and rebuilds the working response under
  /// it; the next sweep draws omega as PG(y + r, psi) at the new r.
  void installShape(double shape) override {
    estimateR_ = !(shape > 0.0);
    if (estimateR_ || shape == r_) return;
    setShape(shape);
    rebuildWorking();
  }

  /// log dnbinom(y_i; r, mu_i) with log mu_i = f(x_i) + c + offset_i, in
  /// log-odds form with psi = log mu - log r:
  ///   lgamma(y+r) - lgamma(r) - lgamma(y+1) + y log p + r log(1 - p),
  /// using the stable log p = -log(1 + e^{-psi}), log(1 - p) = -log(1 + e^psi),
  /// times the row's count: its copies' sum. A row out, masked or of count 0,
  /// is NaN.
  void computeLogLikelihood(const double* totalFits, double,
                            std::size_t numObservations,
                            double* out) const override {
    double lgammaR = misc_logGamma(r_);
    for (std::size_t i = 0; i < numObservations; ++i) {
      if (!isActive(i)) {
        out[i] = std::numeric_limits<double>::quiet_NaN();
        continue;
      }
      double psi = totalFits[i] + anchor(i);
      double y = y_[i];
      out[i] = misc_logGamma(y + r_) - lgammaR - misc_logGamma(y + 1.0) -
               y * logOnePlusExp(-psi) - r_ * logOnePlusExp(psi);
      if (weights_ != nullptr) out[i] *= weights_[i];
    }
  }

  /// A re-derivation reads the COUNT, whichever vector comes in: an offset
  /// moves no count.
  bool lacksDistinctRowsIn(IncomingVector which,
                           const double* values) const override {
    return lacksDistinctCounts(which == IncomingVector::response ? values : y_);
  }

  /// The response transform c = log(max(sum y, 1/2) / sum exp(offset)) over
  /// all n rows; a null offset sums to n. The floor keeps an all-zero response
  /// finite. A non-null \p active restricts both sums to the rows it keeps,
  /// in a loop of its own, and non-null \p counts weight each row's terms by
  /// its count, in another, a count of 0 read as 1 under \p zeroAsOne.
  static double computeShift(const double* y, const double* offset,
                             std::size_t numObservations,
                             const double* active = nullptr,
                             const double* counts = nullptr,
                             bool zeroAsOne = false) {
    double total = 0.0, exposure = 0.0;
    if (counts != nullptr) {
      for (std::size_t i = 0; i < numObservations; ++i) {
        if (active != nullptr && active[i] == 0.0) continue;
        double count = zeroAsOne && counts[i] == 0.0 ? 1.0 : counts[i];
        total += count * y[i];
        exposure += count * (offset != nullptr ? std::exp(offset[i]) : 1.0);
      }
      return std::log(std::max(total, 0.5) / exposure);
    }
    if (active != nullptr) {
      for (std::size_t i = 0; i < numObservations; ++i) {
        if (active[i] == 0.0) continue;
        total += y[i];
        exposure += offset != nullptr ? std::exp(offset[i]) : 1.0;
      }
      return std::log(std::max(total, 0.5) / exposure);
    }
    for (std::size_t i = 0; i < numObservations; ++i) {
      total += y[i];
      exposure += offset != nullptr ? std::exp(offset[i]) : 1.0;
    }
    return std::log(std::max(total, 0.5) / exposure);
  }

private:
  friend struct TestPeer;

  bool isActive(std::size_t i) const {
    return rowsIn_.empty() || rowsIn_[i] != 0.0;
  }
  const double* rowsInPointer() const {
    return rowsIn_.empty() ? nullptr : rowsIn_.data();
  }

  /// rowsIn_ from the mask and the counts: the mask, with 0 at every row of
  /// count 0 (the mask written as ones first where none is installed), and
  /// empty where neither leaves a row out, so the served precisions are omega
  /// by identity exactly when no row is out. Recomposes the composite.
  void composeRowsIn() {
    rowsIn_ = activeRows_;
    if (weights_ != nullptr) {
      std::size_t i = 0;
      while (i < numObservations_ && weights_[i] != 0.0) ++i;
      if (i < numObservations_) {
        if (rowsIn_.empty()) rowsIn_.assign(numObservations_, 1.0);
        for (; i < numObservations_; ++i)
          if (weights_[i] == 0.0) rowsIn_[i] = 0.0;
      }
    }
    if (rowsIn_.empty()) return;
    composite_.resize(numObservations_);
    recompose();
  }

  /// Whether the mask or a count of 0 leaves a row out and the rows kept hold
  /// fewer than two distinct values of \p y.
  bool lacksDistinctCounts(const double* y) const {
    bool anyOut = false;
    double min = std::numeric_limits<double>::infinity(), max = -min;
    for (std::size_t i = 0; i < rowsIn_.size(); ++i) {
      if (rowsIn_[i] == 0.0) {
        anyOut = true;
        continue;
      }
      min = std::min(min, y[i]);
      max = std::max(max, y[i]);
    }
    return anyOut && !(max > min);
  }

  /// c derived from the response, offset and counts in force over the rows
  /// kept, at their counts. Where the rows kept hold fewer than two distinct
  /// counts it is read from every row, a row of count 0 as one of count 1,
  /// so that 0/1 counts give what a mask leaving the same rows out does.
  double deriveShift() const {
    bool fallBack = lacksDistinctCounts(y_);
    return computeShift(y_, offset_, numObservations_,
                        fallBack ? nullptr : rowsInPointer(), weights_,
                        fallBack);
  }

  /// a_i = offset_i + c - log r, what the trees' working response is shifted
  /// by; one expression for every site, so the rebuilds are bitwise the draw's.
  double anchor(std::size_t i) const {
    return (offset_ != nullptr ? offset_[i] : 0.0) + shift_ - logR_;
  }

  void setShape(double r) {
    r_ = r;
    logR_ = std::log(r);
  }

  /// c_i = a_i omega_i, the served precisions while a row is out.
  void recompose() {
    if (rowsIn_.empty()) return;
    for (std::size_t i = 0; i < numObservations_; ++i)
      composite_[i] = rowsIn_[i] * omega_[i];
  }

  /// kappa_i = w_i (y_i - r)/2, the copies' sum. A row of count 0, out of
  /// the likelihood, is stated at a count of 1, so its working response is
  /// the one a masked row holds and its fitted value is bitwise the masked
  /// row's.
  double kappa(std::size_t i) const {
    double half = 0.5 * (y_[i] - r_);
    return weights_ != nullptr && weights_[i] != 0.0 ? weights_[i] * half
                                                     : half;
  }

  /// z_i = kappa_i / omega_i - a_i from the omega in place, every row.
  void rebuildWorking() {
    for (std::size_t i = 0; i < numObservations_; ++i)
      working_[i] = kappa(i) / omega_[i] - anchor(i);
  }

  /// Steps (2)-(3) of the sweep at the CURRENT r: draw omega_i ~ PG(w_i (y_i +
  /// r), psi_i), the copies' unit draws in row order, and rebuild the working
  /// response. A row out's draw is skipped for logistic's reason.
  void drawOmega(ext_rng* rng, const double* totalFits) {
    try {
      for (std::size_t i = 0; i < numObservations_; ++i) {
        if (!isActive(i)) continue;
        double a = anchor(i);
        double omega = omega_[i];
        const RowDraw drawn = polyaGammaRows_.draw(
          i, polyaGammaShape(i), totalFits[i] + a, rowIsMarked(i), rng,
          refreshPoll_, omega);
        if (drawn == RowDraw::stopped) throw RefreshCanceled();
        omega_[i] = omega;
        working_[i] = kappa(i) / omega - a;
        if (drawn == RowDraw::drawn) clearRowMark(i);
      }
    } catch (...) {
      recompose();
      throw;
    }
    recompose();
  }

  /// Deterministic cold start: omega at PG(w (y+r), 0)'s mean w_i (y_i + r)/4,
  /// so the working response starts at 2 (y_i - r)/(y_i + r) - a_i independent
  /// of the fit and the count; the next sweep's draw replaces it. A row of
  /// count 0 takes a count of 1 here, a positive omega it never draws.
  void coldStart() {
    for (std::size_t i = 0; i < numObservations_; ++i) {
      double shape = y_[i] + r_;
      if (weights_ != nullptr && weights_[i] > 0.0) shape *= weights_[i];
      omega_[i] = 0.25 * shape;
    }
    rebuildWorking();
    recompose();
  }

  const double* y_;
  const double* offset_;
  const double* weights_;  // whole counts, null for one row each
  std::size_t numObservations_;
  bool estimateR_;
  double r_;
  double logR_;   // log r_, kept in step by setShape
  double shift_;  // c, the log-mean transform (fitShift)
  std::vector<double> activeRows_;  // the 0/1 mask; empty when none
  // the mask with 0 at every row of count 0; empty when no row is out
  std::vector<double> rowsIn_;
  std::vector<double> composite_;   // c_i = a_i omega_i, served while one is
  std::vector<double> omega_;
  PolyaGammaRows polyaGammaRows_;
  std::vector<double> previousOmega_;  // omega ahead of a refresh drawing r
  std::vector<std::uint8_t> previousMarks_;  // the row marks beside it
  std::vector<double> working_;
  NBShapePrior rPrior_;
};

/// Every kind's row, in ResponseKind's order.
inline constexpr std::array<ResponseFacts, numResponseKinds>
  responseFactsTable{
    GaussianResponse::facts, TResponse::facts, ProbitResponse::facts,
    LogisticResponse::facts, AFTResponse::facts, OrdinalResponse::facts,
    NBResponse::facts, MultinomialResponse::facts};

/// The fixed facts of \p kind, for the life of the program.
constexpr const ResponseFacts& responseFacts(ResponseKind kind) {
  return responseFactsTable[static_cast<std::size_t>(kind)];
}

namespace detail {

/// Whether \p holds is true of every row.
template <typename Predicate>
constexpr bool everyResponseRow(Predicate holds) {
  for (const ResponseFacts& row : responseFactsTable)
    if (!holds(row)) return false;
  return true;
}

static_assert(
  [] {
    for (std::size_t i = 0; i < numResponseKinds; ++i)
      if (static_cast<std::size_t>(responseFactsTable[i].kind) != i)
        return false;
    return true;
  }(),
  "each kind's row sits at the kind's own value");
static_assert(everyResponseRow([](const ResponseFacts& row) {
                return !row.rescalesLatents ||
                       row.latent == Augmentation::truncatedNormal;
              }),
              "the rescaling step moves truncated normal latents");
static_assert(everyResponseRow([](const ResponseFacts& row) {
                return !row.scoresScaledFits ||
                       row.latent == Augmentation::polyaGamma;
              }),
              "the collapsed rescaling move integrates out Polya-Gamma "
              "latents");
static_assert(everyResponseRow([](const ResponseFacts& row) {
                return !row.carriesResidualDf ||
                       row.latent == Augmentation::gammaMixture;
              }),
              "a residual df is that of a Gamma mixture");
static_assert(everyResponseRow([](const ResponseFacts& row) {
                return !row.precisionChannelFree ||
                       row.latent == Augmentation::none ||
                       row.latent == Augmentation::truncatedNormal;
              }),
              "latent precisions take the channel a variance forest needs");
static_assert(everyResponseRow([](const ResponseFacts& row) {
                return !row.hasResidualScale ||
                       row.units == ResponseUnits::range;
              }),
              "a residual scale is stated in the response's range");
static_assert(everyResponseRow([](const ResponseFacts& row) {
                return !row.admittedByAmplitudeCoupling ||
                       row.latentScale != LatentScale::notStated;
              }),
              "the amplitude coupling needs a scale to state sizes against");

}  // namespace detail

}  // namespace bartcore

#endif  // BARTCORE_MODEL_HPP
