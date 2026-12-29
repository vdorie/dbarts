#ifndef BARTCORE_CAPABILITIES_HPP
#define BARTCORE_CAPABILITIES_HPP

#include <cstddef>
#include <cstdint>
#include <functional>
#include <type_traits>

#include "data.hpp"
#include "draw_order.hpp"

namespace bartcore {

// The functions only some samplers have, a facet for each creation fact that
// decides it. A caller reaches one through SamplerCapabilities alone, which
// holds a facet exactly where the sampler has it; what a facet's function still
// refuses is narrower than the facet, an index or a value the sampler does not
// take, and one with nothing left to refuse answers true. A facet is borrowed
// from its sampler and never deleted through, so each destructor is protected
// and not virtual.

/// A free residual scale: a kind of response with one, and no variance forest,
/// which owns the scale where it is present.
class ResidualScaleControl {
public:
  /// Holds sigma at \p sigmaOriginalScale on every chain until the chain's next
  /// sigma draw.
  virtual void setSigma(double sigmaOriginalScale) = 0;

protected:
  ~ResidualScaleControl() = default;
};

/// A per-row event status (aft).
class CensoringControl {
public:
  /// Installs a per-row status on every chain, numObservations values, 1 an
  /// event and 0 a right-censored row, read and not retained. Each chain
  /// rebuilds its censoring structure against its observed times; nothing is
  /// drawn and no fit moves. Where the response moves too, call this BEFORE
  /// setResponse, whose rebuild then serves the pair once.
  virtual void setSurvivalStatus(const double* status) = 0;

protected:
  ~CensoringControl() = default;
};

/// A Student-t residual's degrees of freedom.
class ResidualDfControl {
public:
  /// Installs a df on every chain; false, writing nothing, at a value that is
  /// not finite.
  virtual bool setResidualDf(double residualDf) = 0;

protected:
  ~ResidualDfControl() = default;
};

/// A negative-binomial response's shape r.
class ShapeControl {
public:
  /// Installs a shape on every chain, one not positive drawing it; false,
  /// writing nothing, at a NaN or a shape above NBShapePrior::largest.
  virtual bool setNegativeBinomialShape(double shape) = 0;
  /// Chain chainNum's shape in force - the same scalar the recorded shape
  /// channel stores once per kept draw, read mid-sweep and without serializing
  /// state.
  virtual double shapeParameter(std::size_t chainNum) const = 0;

protected:
  ~ShapeControl() = default;
};

/// A binomial response, successes out of per-row trials: a logistic one built
/// with SamplerOptions::trials.
class BinomialCountsControl {
public:
  /// Installs borrowed successes and trials, one per row, in every chain,
  /// drawing nothing. Chain::setBinomialCounts states the semantics.
  virtual bool setBinomialCounts(const double* successes,
                                 const double* trials) = 0;

protected:
  ~BinomialCountsControl() = default;
};

/// A heteroscedastic variance forest.
class VarianceForestSurface {
public:
  /// The variance surface s^2(x) on new rows, original scale, laid out as
  /// SamplerBase::predict lays out its fits: from every saved draw, or, without
  /// saved trees or under current, from the live ones. pollInterrupt and layout
  /// are predict's.
  virtual void predictVariance(const PredictorSource& source,
                               std::size_t numTestObservations, bool current,
                               std::size_t numThreads,
                               const std::function<bool()>& pollInterrupt,
                               DrawLayout layout, double* out) = 0;
  /// One nothing interrupts, from the saved draws where there are any.
  void predictVariance(const PredictorSource& source,
                       std::size_t numTestObservations, std::size_t numThreads,
                       double* out) {
    predictVariance(source, numTestObservations, false, numThreads, {},
                    DrawLayout::byDraw, out);
  }
  /// Chain chainNum's CURRENT variance surface s^2(x) on the ORIGINAL response
  /// scale over the training rows (test false, numObservations doubles) or the
  /// test rows (test true, numTestObservations doubles) - the quantity a
  /// recorded sweep's variance channel carries, read without a run. False,
  /// writing nothing, at a test read with no test rows. Non-const because the
  /// test read rebuilds a surface only a recorded sweep maintains.
  virtual bool currentVarianceFits(std::size_t chainNum, bool test,
                                   double* out) = 0;

protected:
  ~VarianceForestSurface() = default;
};

/// Outcome of a basis install that takes a numeric forest's default scale
/// again from the column it installs (Sampler::setForestBasisRescaled).
/// refused: nothing was installed and no prior moved. rescaled: the column
/// was installed and the forest's default restated from its scale.
/// keptTooFewRows, keptConstant and keptTotalAtMostOne: the column was
/// installed and the scale in force kept, fewer than two rows being in the
/// likelihood, the column having no scale over the rows in
/// (basisColumnScale), or, under frequency weights, the counts over the rows
/// in totaling at most 1 (BasisScaleError::totalAtMostOne). Nothing is raised:
/// the caller decides what to say.
enum class BasisRescaleResult : std::uint8_t {
  refused,
  rescaled,
  keptTooFewRows,
  keptConstant,
  keptTotalAtMostOne
};

/// Forests composed through scalar amplitudes, each forest's fit times its
/// basis times its own coefficients: SamplerShape::numAmplitudes coordinates in
/// all, SamplerBase::numForestAmplitudes of them forest by forest.
class AmplitudeCoupling {
public:
  /// Chain chainNum's amplitudes, SamplerShape::numAmplitudes values
  /// forest-major.
  virtual bool amplitudes(std::size_t chainNum, double* out) const = 0;
  /// Installs forest forestIndex's n x numColumns ROW-major basis, COPIED, in
  /// every chain; false, installing nothing, on an index naming no forest or on
  /// a basis it refuses (a zero width, a non-finite value). The SOLE
  /// basis-mutation route.
  virtual bool setForestBasis(std::size_t forestIndex, const double* values,
                              std::size_t numColumns) = 0;
  /// Installs forest forestIndex's one-column numeric basis as setForestBasis
  /// does and takes the forest's default scale again from it, over the rows
  /// then in the likelihood; the outcome says whether it was refused, restated
  /// or installed with the scale in force kept.
  /// Sampler::setForestBasisRescaled states the semantics.
  virtual BasisRescaleResult setForestBasisRescaled(
    std::size_t forestIndex, const double* values,
    std::size_t numColumns) = 0;
  /// Installs forest forestIndex's basis at the test rows, numTestObservations
  /// x numColumns values, ROW-major and BORROWED, null for a forest with no
  /// basis: what its recorded test fits enter the combination by.
  /// Sampler::setTestBasis states what the caller keeps true of it.
  virtual void setTestBasis(std::size_t forestIndex, const double* values,
                            std::size_t numColumns) = 0;
  /// Per-forest RAW fits for new rows of a borrowed predictor view: forest f's
  /// own internal-scale total into out + f * numTestObservations, with no
  /// amplitude glue, no response transform and no offset folded in - all three
  /// belong to the combination, which off the training rows is the caller's.
  /// out is numTestObservations x numForests x numSavedDraws x numChains, and
  /// one slab per chain, from the live trees, without saved trees or under
  /// current. pollInterrupt and layout are SamplerBase::predict's.
  virtual void predictPerForest(const PredictorSource& source,
                                std::size_t numTestObservations, bool current,
                                std::size_t numThreads,
                                const std::function<bool()>& pollInterrupt,
                                DrawLayout layout, double* out) = 0;
  /// One nothing interrupts, from the saved draws where there are any.
  void predictPerForest(const PredictorSource& source,
                        std::size_t numTestObservations,
                        std::size_t numThreads, double* out) {
    predictPerForest(source, numTestObservations, false, numThreads, {},
                     DrawLayout::byDraw, out);
  }
  /// Installs (or clears, at a null vector) a borrowed per-observation weight
  /// on forest forestIndex in every chain; false, installing nothing, when the
  /// index names no forest. Chain::setForestWeights states the semantics.
  virtual bool setForestWeights(std::size_t forestIndex,
                                const double* weights) = 0;
  /// Restates a calibration-map forest's spread on every chain: the trees'
  /// leaf scale, which no coefficient's prior reads; false, writing nothing,
  /// off a map forest. Chain::setForestMapSd states the semantics.
  virtual bool setForestMapSd(std::size_t forestIndex, double sd) = 0;
  /// States a calibration-map forest's coefficient on every chain: held, or
  /// drawn from df (NaN none, +inf the normal), with a finite sd stated first;
  /// false, writing nothing, where any chain refuses it.
  /// Chain::setForestCoefficientPrior states the semantics.
  virtual bool setForestCoefficientPrior(std::size_t forestIndex, bool held,
                                         double df, double sd) = 0;

protected:
  ~AmplitudeCoupling() = default;
};

/// Forests composed through a softmax over an n x K count matrix the coupling
/// owns, K being SamplerShape::numReportedLocations. n and K are fixed between
/// whole-data replacements, so the caller validates the shapes.
class CountsCoupling {
public:
  /// Installs a borrowed replacement count matrix (n x K, category-major) and
  /// its per-observation trials in every chain. Chain::setCounts states the
  /// semantics.
  virtual bool setCounts(const int* counts, const double* trials) = 0;
  /// Installs a borrowed n x K category offset (category-major) on the
  /// coupling's linear predictor in every chain, clearing it at a null pointer.
  /// Distinct from setOffset, which the response model adds after the forests
  /// are combined. Chain::setCategoryOffset states the semantics.
  virtual bool setCategoryOffset(const double* offset) = 0;
  /// Installs a borrowed nTest x K test offset (category-major) on the reported
  /// test blend in every chain, clearing it at a null pointer. Sized to the
  /// current test store. Chain::setCategoryTestOffset states the semantics.
  virtual bool setCategoryTestOffset(const double* offset) = 0;

protected:
  ~CountsCoupling() = default;
};

/// One additive location per row: every sampler but one that reports a
/// probability per category.
class AdditiveLocation {
public:
  /// Chain chainNum's combined per-observation location on the RESPONSE scale
  /// and WITHOUT the offset (numObservations doubles) - the quantity the
  /// recorded training channel carries with the offset folded in. Non-const
  /// because the read refills the combiner's scratch buffer.
  virtual bool fitsWithoutOffset(std::size_t chainNum, double* out) = 0;

protected:
  ~AdditiveLocation() = default;
};

/// What a sampler can do beyond SamplerBase: a facet for each set of functions,
/// null where the sampler has none of them. Which are present is fixed when a
/// sampler is created, so one answer holds for its life; the pointers are the
/// sampler's own and die with it. A const sampler's are pointers to const, so
/// it hands out the reads and none of the writes.
template <bool IsConst>
struct BasicSamplerCapabilities {
  template <typename Facet>
  using Pointer = std::conditional_t<IsConst, const Facet*, Facet*>;

  Pointer<ResidualScaleControl> residualScale = nullptr;
  Pointer<CensoringControl> censoring = nullptr;
  Pointer<ResidualDfControl> residualDf = nullptr;
  Pointer<ShapeControl> shape = nullptr;
  Pointer<BinomialCountsControl> binomialCounts = nullptr;
  Pointer<VarianceForestSurface> varianceForest = nullptr;
  Pointer<AmplitudeCoupling> amplitudeCoupling = nullptr;
  Pointer<CountsCoupling> countsCoupling = nullptr;
  Pointer<AdditiveLocation> additiveLocation = nullptr;
};
using SamplerCapabilities = BasicSamplerCapabilities<false>;
using ConstSamplerCapabilities = BasicSamplerCapabilities<true>;

// Bridge entry points longjmp out of Rf_error past every destructor, so the
// answer may own nothing.
static_assert(std::is_trivially_destructible_v<SamplerCapabilities> &&
                std::is_trivially_destructible_v<ConstSamplerCapabilities>,
              "SamplerCapabilities must not own storage: Rf_error skips its "
              "dtor");

}  // namespace bartcore

#endif // BARTCORE_CAPABILITIES_HPP
