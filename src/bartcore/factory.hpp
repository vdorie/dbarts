#ifndef BARTCORE_FACTORY_HPP
#define BARTCORE_FACTORY_HPP

#include <cmath>
#include <cstddef>
#include <memory>
#include <utility>

#include "facade.hpp"
#include "sampler.hpp"

namespace bartcore {

/// A sampler over leaf model L, or null where its creation refused what it was
/// handed (Sampler::creationRefused). Every factory builds its sampler here, so
/// that refusal reaches the caller through the null return the factories
/// already use for one - not through an exception, which a caller across a C
/// boundary could not take.
template <IntegrableLeafModel L, typename ResidT = double, typename... Args>
inline std::unique_ptr<SamplerBase> makeSampler(Args&&... args) {
  auto sampler =
    std::make_unique<Sampler<L, ResidT>>(std::forward<Args>(args)...);
  if (sampler->creationRefused()) return nullptr;
  return sampler;
}

/// What a factory builds, which bounds the compositions it takes: one forest,
/// or several by amplitudes or by category.
enum class SamplerForm { oneForest, severalForests };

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

/// Whether a leaf covariate can be read from column \p j of the predictors a
/// factory is handed: any column of a source, whose build keeps the covariates,
/// and of a built store one whose values it kept.
inline bool holdsRawValues(const PredictorSource&, std::size_t) { return true; }
inline bool holdsRawValues(const ColumnStore& store, std::size_t j) {
  return store.servesRawColumn(j);
}

/// Whether each designated leaf covariate is a column in range that holds raw
/// values and is not split by subset, its category codes having no order. An
/// ordered factor is taken, as its standardized level codes, i.e. as equally
/// spaced interval data.
template <typename Predictors>
inline bool leafCovariateDesignationIsValid(const SamplerOptions& options,
                                            const Predictors& predictors,
                                            std::size_t numPredictors) {
  if (options.leafCovariateColumns == nullptr) return false;
  for (std::size_t k = 0; k < options.numLeafCovariates; ++k) {
    std::size_t j = options.leafCovariateColumns[k];
    if (j >= numPredictors || predictors.splitsBySubset(j) ||
        !holdsRawValues(predictors, j))
      return false;
  }
  return true;
}

/// Whether no factory of \p form builds the composition \p options describe,
/// for a response of the kind \p facts states over \p predictors, a
/// PredictorSource or a built store. Every factory asks here before it builds
/// anything, so none drops what it cannot honor and no two answer differently.
///
/// - Trials belong to a kind that takes them.
/// - A monotone constraint is the constant leaf's, on columns split by
///   threshold, of one forest.
/// - Leaf covariates are one forest's, designated as
///   leafCovariateDesignationIsValid asks.
/// - A variance forest stands beside one forest of unconstrained constant
///   leaves. It routes through the per-observation weight channel, so it is
///   admitted where that channel is free (ResponseFacts::precisionChannelFree):
///   gaussian, and aft, whose contained Gaussian carries a null weight pointer
///   and whose censored latents are drawn at the row's own scale rather than a
///   shared sigma. A residual df stated for a kind that has none is refused
///   beside it.
/// - The single-precision residual is the constant leaf's, constrained or not,
///   in one forest or several; a multinomial response does not take it.
template <typename Predictors>
inline bool compositionIsRefused(SamplerForm form,
                                 const SamplerOptions& options,
                                 const ResponseFacts& facts,
                                 const Predictors& predictors,
                                 std::size_t numPredictors) {
  if (options.trials != nullptr && !facts.takesTrials) return true;

  const bool monotone = monotoneConstraintIsActive(options, numPredictors);
  if (monotone) {
    if (form == SamplerForm::severalForests) return true;
    for (std::size_t j = 0; j < numPredictors; ++j)
      if (options.monotoneDirections[j] != 0 && predictors.splitsBySubset(j))
        return true;
  }

  const bool covariates = options.numLeafCovariates != 0;
  if (covariates &&
      (monotone || form == SamplerForm::severalForests ||
       !leafCovariateDesignationIsValid(options, predictors, numPredictors)))
    return true;

  // what only one forest of unconstrained constant leaves takes
  const bool plainForest =
    form != SamplerForm::severalForests && !monotone && !covariates;
  if (options.numVarianceTrees != 0 &&
      (!plainForest || !facts.precisionChannelFree ||
       (std::isfinite(options.residualDf) && !facts.carriesResidualDf)))
    return true;
  return options.fp32Residual &&
         (covariates || facts.kind == ResponseKind::multinomial);
}

/// Calls make<ResidT>() on the precision \p options have the running residual
/// stored in.
template <typename Make>
inline std::unique_ptr<SamplerBase>
withStoredType(const SamplerOptions& options, Make&& make) {
  return options.fp32Residual ? make.template operator()<float>()
                              : make.template operator()<double>();
}

/// Calls make<L, ResidT>() on the leaf model and the stored precision of the
/// running residual that \p options choose for one forest: the monotone leaf
/// under an active constraint, the linear leaf, in double alone, where
/// covariates are designated, and else the constant leaf. The options are ones
/// compositionIsRefused takes, so nothing here is dropped.
template <typename Make>
inline std::unique_ptr<SamplerBase> withLeaf(const SamplerOptions& options,
                                             std::size_t numPredictors,
                                             Make&& make) {
  if (options.numLeafCovariates != 0)
    return make.template operator()<LinearGaussianLeaf, double>();
  const bool monotone = monotoneConstraintIsActive(options, numPredictors);
  return withStoredType(options, [&]<typename ResidT>() {
    return monotone
             ? make.template operator()<MonotoneConstantGaussianLeaf, ResidT>()
             : make.template operator()<ConstantGaussianLeaf, ResidT>();
  });
}

/// A sampler of one forest over the predictors handed: options.predictors, or
/// the dense block \p x where those are not given. rngs supplies one generator
/// per chain, options.numChains of them, as for every factory. Null where the
/// composition is refused (compositionIsRefused) or the creation is
/// (Sampler::creationRefused); the caller words its own error.
inline std::unique_ptr<SamplerBase> createSampler(
  const double* x, const double* y, std::size_t numObservations,
  std::size_t numPredictors, const double* weights, const double* offset,
  ResponseFamily family, double sigmaEstimate, double sigmaDf,
  double sigmaRawScale, const SamplerOptions& options, ext_rng* const* rngs) {
  if (compositionIsRefused(
        SamplerForm::oneForest, options,
        responseFacts(responseKindFor(family, options.residualDf)),
        options.predictors, numPredictors))
    return nullptr;
  return withLeaf(options, numPredictors, [&]<typename L, typename ResidT>() {
    return makeSampler<L, ResidT>(x, y, numObservations, numPredictors, weights,
                                  offset, family, sigmaEstimate, sigmaDf,
                                  sigmaRawScale, options, rngs);
  });
}

/// As createSampler, but over a pre-built store - typically a row-subset
/// view (ColumnStore::buildFromParent) sharing a parent's cut grid.
/// y/weights/offset match the store's observations and stay alive for the
/// sampler's lifetime; the raw-x mutation surface must not be called on the
/// result when the store holds no raw values. Every designated leaf covariate
/// must be a column the store serves raw values of, which a view gathers when
/// built with the designation.
inline std::unique_ptr<SamplerBase> createSamplerOverStore(
  ColumnStore&& store, const double* y, const double* weights,
  const double* offset, ResponseFamily family, double sigmaEstimate,
  double sigmaDf, double sigmaRawScale, const SamplerOptions& options,
  ext_rng* const* rngs) {
  if (compositionIsRefused(
        SamplerForm::oneForest, options,
        responseFacts(responseKindFor(family, options.residualDf)), store,
        store.numPredictors))
    return nullptr;
  return withLeaf(
    options, store.numPredictors, [&]<typename L, typename ResidT>() {
      return makeSampler<L, ResidT>(std::move(store), y, weights, offset,
                                    family, sigmaEstimate, sigmaDf,
                                    sigmaRawScale, options, rngs);
    });
}

/// A K-forest combining sampler, bcf's two-forest shape being its K = 2
/// instance: constant leaves only - the family rides the spec and selects a
/// runtime response model, exactly as it does on the single-forest path. Null as
/// createSampler's is, and on a kind of response the coupling does not take
/// (ResponseFacts::admittedByAmplitudeCoupling).
inline std::unique_ptr<SamplerBase> createAmplitudeSampler(
  const double* x, const double* y, std::size_t numObservations,
  std::size_t numPredictors, const double* weights, const double* offset,
  double sigmaEstimate, double sigmaDf, double sigmaRawScale,
  const SamplerOptions& options, const AmplitudeSpec& spec,
  ext_rng* const* rngs) {
  const ResponseFacts& facts =
    responseFacts(responseKindFor(spec.family, options.residualDf));
  // the kinds not admitted: Student-t errors need their df block, ordinal its
  // threshold block and nbinom its shape block shown to interleave with the
  // amplitude block, and aft, which draws sigma, its censoring status threaded
  // here. Each is refused rather than built as a gaussian response
  if (!facts.admittedByAmplitudeCoupling ||
      compositionIsRefused(SamplerForm::severalForests, options, facts,
                           options.predictors, numPredictors))
    return nullptr;
  return withStoredType(options, [&]<typename ResidT>() {
    return makeSampler<ConstantGaussianLeaf, ResidT>(
      x, y, numObservations, numPredictors, weights, offset, sigmaEstimate,
      sigmaDf, sigmaRawScale, options, spec, rngs);
  });
}

/// A K-forest multinomial (softmax) sampler: constant leaves only, in double.
/// Its counts and their totals ride the spec, never options.trials. Null as
/// createSampler's is.
inline std::unique_ptr<SamplerBase> createMultinomialSampler(
  const double* x, std::size_t numObservations, std::size_t numPredictors,
  const SamplerOptions& options, const MultinomialSpec& spec,
  ext_rng* const* rngs) {
  if (compositionIsRefused(SamplerForm::severalForests, options,
                           responseFacts(ResponseKind::multinomial),
                           options.predictors, numPredictors))
    return nullptr;
  return makeSampler<ConstantGaussianLeaf>(
    x, numObservations, numPredictors, options, spec, rngs);
}

}  // namespace bartcore

#endif  // BARTCORE_FACTORY_HPP
