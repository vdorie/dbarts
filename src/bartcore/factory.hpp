#ifndef BARTCORE_FACTORY_HPP
#define BARTCORE_FACTORY_HPP

#include <cmath>
#include <cstddef>
#include <memory>
#include <utility>

#include "facade.hpp"
#include "sampler.hpp"

namespace bartcore {

/// A sampler over leaf model L, or null when its creation build refused a
/// predictor cell the store cannot represent. Every factory that INGESTS
/// values builds its sampler here, so the engine's own ingestion check reaches
/// a host through the null return the factories already use for a refusal - not
/// through an exception, which the hosts that raise on it cannot carry across
/// their C boundary. A factory over a pre-built store ingests nothing and
/// constructs directly.
template <IntegrableLeafModel L, typename ResidT = double, typename... Args>
inline std::unique_ptr<SamplerBase> makeIngestingSampler(Args&&... args) {
  auto sampler =
    std::make_unique<Sampler<L, ResidT>>(std::forward<Args>(args)...);
  if (sampler->ingestionRefused()) return nullptr;
  return sampler;
}

namespace detail {

/// createSampler's constant-leaf branch over the response families, reached
/// only after its refusals and its monotone dispatch, so it reads no
/// direction; not a factory of its own. rngs supplies one generator per
/// chain (options.numChains of them).
///
/// The opt-in fp32 running residual (options.fp32Residual) mints ONE extra
/// instantiation - the gaussian constant leaf with ResidT = float - and only
/// on that branch; every other family/leaf keeps the fp64 engine. The R bridge
/// validates the gaussian-constant-leaf gate before setting the flag; a
/// non-gaussian request never reaches the float branch.
inline std::unique_ptr<SamplerBase> createConstantLeafSampler(
  const double* x, const double* y, std::size_t numObservations,
  std::size_t numPredictors, const double* weights, const double* offset,
  ResponseFamily family, double sigmaEstimate, double sigmaDf,
  double sigmaRawScale, const SamplerOptions& options, ext_rng* const* rngs) {
  if (options.fp32Residual &&
      responseFacts(responseKindFor(family, options.residualDf))
        .admitsSinglePrecision)
    return makeIngestingSampler<ConstantGaussianLeaf, float>(
      x, y, numObservations, numPredictors, weights, offset, family,
      sigmaEstimate, sigmaDf, sigmaRawScale, options, rngs);
  return makeIngestingSampler<ConstantGaussianLeaf>(
    x, y, numObservations, numPredictors, weights, offset, family,
    sigmaEstimate, sigmaDf, sigmaRawScale, options, rngs);
}

}  // namespace detail

/// Shared designation check for the leaf-covariate dispatchers: every
/// designated column must be in range, non-categorical, and able to serve
/// contiguous raw values - the callers differ only in how they answer those
/// last two questions.
template <typename IsCategorical, typename ServesRawValues>
inline bool leafCovariateDesignationIsValid(const SamplerOptions& options,
                                            std::size_t numPredictors,
                                            IsCategorical isCategorical,
                                            ServesRawValues servesRawValues) {
  if (options.leafCovariateColumns == nullptr) return false;
  for (std::size_t k = 0; k < options.numLeafCovariates; ++k) {
    std::size_t j = options.leafCovariateColumns[k];
    if (j >= numPredictors || isCategorical(j) || !servesRawValues(j))
      return false;
  }
  return true;
}

/// Whether any predictor carries a nonzero monotone direction (the constrained
/// leaf's construction-time selector); a null spec or an all-zero vector keeps
/// the unchanged constant-leaf path. A factory that cannot honor an active
/// constraint refuses it rather than build a sampler without it.
inline bool monotoneConstraintIsActive(const SamplerOptions& options,
                                       std::size_t numPredictors) {
  if (options.monotoneDirections == nullptr) return false;
  for (std::size_t j = 0; j < numPredictors; ++j)
    if (options.monotoneDirections[j] != 0) return true;
  return false;
}

/// Whether createSampler refuses the monotone directions: a nonzero direction
/// on a subset-splitting column, whose category codes are unordered, so that
/// monotonicity is undefined on them (an ordered factor takes one, its level
/// codes being ordered); or any nonzero direction beside leaf covariates, as
/// the monotone leaf is the constant one alone.
inline bool monotoneDirectionsAreRefused(const SamplerOptions& options,
                                         std::size_t numPredictors) {
  if (!monotoneConstraintIsActive(options, numPredictors)) return false;
  if (options.numLeafCovariates != 0) return true;
  for (std::size_t j = 0; j < numPredictors; ++j)
    if (options.monotoneDirections[j] != 0 &&
        options.predictors.splitsBySubset(j))
      return true;
  return false;
}

/// Whether a heteroscedastic variance forest is refused for this model. The
/// forest routes through the per-observation weight channel, so it is admitted
/// exactly where that channel is free (ResponseFacts::precisionChannelFree):
/// gaussian, and aft, whose contained Gaussian carries a null weight pointer
/// and whose censored latents are drawn at the row's own scale rather than a
/// shared sigma. Refused for a non-constant mean leaf too, the monotone
/// instantiation included, and for a residual df stated for a kind that has
/// none, which would otherwise be dropped without a word. Every sampler factory
/// that can build one asks here, so the two cannot drift. False off a variance
/// forest, which short-circuits the monotone scan.
inline bool varianceForestIsRefused(const SamplerOptions& options,
                                    ResponseFamily family,
                                    std::size_t numPredictors) {
  if (options.numVarianceTrees == 0) return false;
  const ResponseFacts& facts =
    responseFacts(responseKindFor(family, options.residualDf));
  return !facts.precisionChannelFree ||
         (std::isfinite(options.residualDf) && !facts.carriesResidualDf) ||
         options.numLeafCovariates != 0 ||
         monotoneConstraintIsActive(options, numPredictors);
}

/// Trials are a binomial response's, refused under a kind that takes none.
inline bool trialsAreRefused(const SamplerOptions& options,
                             ResponseFamily family) {
  return options.trials != nullptr &&
         !responseFacts(responseKindFor(family, options.residualDf))
            .takesTrials;
}

/// Dispatch on the leaf model: designated leaf covariates select the
/// linear-leaf instantiation - or the GP one under options.gpLeaves - an
/// active monotone constraint the monotone constant leaf, and anything else
/// the constant leaf. Returns null on an invalid designation - a column out of
/// range, or a subset-splitting column (its category codes are unordered;
/// interact through splits instead) - which the host turns into its own
/// error. An ordered factor is admissible, entering as its standardized level
/// codes, i.e. as equally-spaced interval data. Null also on refused monotone
/// directions (monotoneDirectionsAreRefused), a refused variance forest or
/// trials, and a refused ingestion: a factor cell the store cannot represent
/// (see makeIngestingSampler).
inline std::unique_ptr<SamplerBase> createSampler(
  const double* x, const double* y, std::size_t numObservations,
  std::size_t numPredictors, const double* weights, const double* offset,
  ResponseFamily family, double sigmaEstimate, double sigmaDf,
  double sigmaRawScale, const SamplerOptions& options, ext_rng* const* rngs) {
  // refused before any Chain is built
  if (varianceForestIsRefused(options, family, numPredictors) ||
      trialsAreRefused(options, family) ||
      monotoneDirectionsAreRefused(options, numPredictors))
    return nullptr;
  if (monotoneConstraintIsActive(options, numPredictors))
    return makeIngestingSampler<MonotoneConstantGaussianLeaf>(
      x, y, numObservations, numPredictors, weights, offset, family,
      sigmaEstimate, sigmaDf, sigmaRawScale, options, rngs);
  if (options.numLeafCovariates == 0)
    return detail::createConstantLeafSampler(
      x, y, numObservations, numPredictors, weights, offset, family,
      sigmaEstimate, sigmaDf, sigmaRawScale, options, rngs);

  // CSC-backed columns hold no contiguous raw values for a leaf model: a
  // design whose every column is CSC-backed is refused outright, a mixed one
  // per designated column
  if (predictorSourceIsAllCsc(options.predictors, numPredictors))
    return nullptr;
  if (!leafCovariateDesignationIsValid(
        options, numPredictors,
        [&](std::size_t j) { return options.predictors.splitsBySubset(j); },
        [&](std::size_t j) { return options.predictors.sourceOf(j) >= 0; }))
    return nullptr;
  if (options.gpLeaves)
    return makeIngestingSampler<GPGaussianLeaf>(
      x, y, numObservations, numPredictors, weights, offset, family,
      sigmaEstimate, sigmaDf, sigmaRawScale, options, rngs);
  return makeIngestingSampler<LinearGaussianLeaf>(
    x, y, numObservations, numPredictors, weights, offset, family,
    sigmaEstimate, sigmaDf, sigmaRawScale, options, rngs);
}

/// As createSampler, but over a pre-built store - typically a row-subset
/// view (ColumnStore::buildFromParent) sharing a parent's cut grid.
/// y/weights/offset match the store's observations and stay alive for the
/// sampler's lifetime; the raw-x mutation surface must not be called on the
/// result when the store holds no raw values. Designated leaf covariates
/// select the linear-leaf instantiation exactly as createSampler does, with
/// one extra requirement: the store must serve raw values for every
/// designated column (a view gathers them when built with the designation).
/// Returns null on an invalid designation, on a refused variance forest or
/// trials, and on any active monotone constraint, which no instantiation here
/// honors.
inline std::unique_ptr<SamplerBase> createSamplerOverStore(
  ColumnStore&& store, const double* y, const double* weights,
  const double* offset, ResponseFamily family, double sigmaEstimate,
  double sigmaDf, double sigmaRawScale, const SamplerOptions& options,
  ext_rng* const* rngs) {
  // as createSampler: the same refusal, so a view cannot build a composition
  // the full-data factory declines
  if (varianceForestIsRefused(options, family, store.numPredictors) ||
      trialsAreRefused(options, family) ||
      monotoneConstraintIsActive(options, store.numPredictors))
    return nullptr;
  if (options.numLeafCovariates == 0)
    return std::make_unique<Sampler<ConstantGaussianLeaf>>(
      std::move(store), y, weights, offset, family, sigmaEstimate, sigmaDf,
      sigmaRawScale, options, rngs);

  if (!leafCovariateDesignationIsValid(
        options, store.numPredictors,
        [&](std::size_t j) { return store.splitsBySubset(j); },
        [&](std::size_t j) { return store.rawColumn(j) != nullptr; }))
    return nullptr;
  if (options.gpLeaves)
    return std::make_unique<Sampler<GPGaussianLeaf>>(
      std::move(store), y, weights, offset, family, sigmaEstimate, sigmaDf,
      sigmaRawScale, options, rngs);
  return std::make_unique<Sampler<LinearGaussianLeaf>>(
    std::move(store), y, weights, offset, family, sigmaEstimate, sigmaDf,
    sigmaRawScale, options, rngs);
}

/// A K-forest combining sampler, bcf's two-forest shape
/// being its K = 2 instance: constant-leaf only, so the single instantiation -
/// the family rides the spec and selects a runtime response model, exactly as
/// it does on the single-forest path. rngs supplies one generator per chain.
/// Returns null on any active monotone constraint, which the instantiation
/// does not honor, and on a kind of response the coupling does not take
/// (ResponseFacts::admittedByAmplitudeCoupling).
inline std::unique_ptr<SamplerBase> createAmplitudeSampler(
  const double* x, const double* y, std::size_t numObservations,
  std::size_t numPredictors, const double* weights, const double* offset,
  double sigmaEstimate, double sigmaDf, double sigmaRawScale,
  const SamplerOptions& options, const AmplitudeSpec& spec,
  ext_rng* const* rngs) {
  // only the single-forest chain builds a variance forest and only
  // createSampler a monotone leaf, so accepting either at these two factories
  // would drop it silently
  if (options.numVarianceTrees > 0 ||
      monotoneConstraintIsActive(options, numPredictors))
    return nullptr;
  // the doors: Student-t errors need their df block, ordinal its threshold
  // block and nbinom its shape block shown to interleave with the amplitude
  // block, and aft, which draws sigma, its censoring status threaded here. Each
  // is refused rather than built as a gaussian response
  if (!responseFacts(responseKindFor(spec.family, options.residualDf))
         .admittedByAmplitudeCoupling)
    return nullptr;
  if (trialsAreRefused(options, spec.family)) return nullptr;
  return makeIngestingSampler<ConstantGaussianLeaf>(
    x, y, numObservations, numPredictors, weights, offset, sigmaEstimate,
    sigmaDf, sigmaRawScale, options, spec, rngs);
}

/// A K-forest multinomial (softmax) sampler: constant-leaf only, so the
/// single instantiation. rngs supplies one generator per chain. Returns null
/// on any active monotone constraint, as createAmplitudeSampler does.
inline std::unique_ptr<SamplerBase> createMultinomialSampler(
  const double* x, std::size_t numObservations, std::size_t numPredictors,
  const SamplerOptions& options, const MultinomialSpec& spec,
  ext_rng* const* rngs) {
  // as createAmplitudeSampler; its counts ride the spec, never trials
  if (options.numVarianceTrees > 0 || options.trials != nullptr ||
      monotoneConstraintIsActive(options, numPredictors))
    return nullptr;
  return makeIngestingSampler<ConstantGaussianLeaf>(
    x, numObservations, numPredictors, options, spec, rngs);
}

}  // namespace bartcore

#endif  // BARTCORE_FACTORY_HPP
