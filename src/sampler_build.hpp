#ifndef SAMPLER_BUILD_HPP
#define SAMPLER_BUILD_HPP

// The one way a description becomes a sampler, with no R in it: every creation
// route fills a dbarts_sampler_spec and, beside it, what that struct does not
// yet state.

#include <cstddef> // size_t
#include <memory>  // unique_ptr
#include <vector>

#include <dbarts/dbarts.h>

#include "bridge_core.hpp"
#include "spec_extension.hpp"

namespace bartcore_bridge {

/// Copies a caller's structSize-led struct at \p given into the \p knownSize
/// bytes at \p known, which lead with a size_t set to \p knownSize, reading
/// \p given's own size and taking what lies past it as zero. Errors on a size
/// of 0, the remedy being \p initializer or \p type's _init entry, on one below
/// \p firstSize, the struct's size at its first release, and on one past
/// knownSize where a byte there is not zero, naming the first byte. \p name is
/// the caller's word for the struct and \p type its C type, \p caller labels
/// the errors.
void readSizedStruct(void* known, std::size_t knownSize, std::size_t firstSize,
                     const void* given, const char* name, const char* type,
                     const char* initializer, const char* caller);

/// The structSize of a caller's struct, by itself. Errors, as readSizedStruct
/// does, on a null \p given and on a size of 0 or below \p firstSize.
std::size_t readStructSize(const void* given, std::size_t firstSize,
                           const char* name, const char* type,
                           const char* initializer, const char* caller);

/// Writes a caller's structSize-led struct afresh, for the entry \p caller that
/// stands in for its initializer: the \p knownSize bytes at \p initial, which
/// are that initializer's, cut or followed by zeros to \p givenSize, the
/// caller's size of it, which becomes its structSize. Errors, writing nothing,
/// as readSizedStruct does on a null \p given and on a size below
/// \p firstSize, 0 included.
void initializeSizedStruct(void* given, std::size_t givenSize,
                           const void* initial, std::size_t knownSize,
                           std::size_t firstSize, const char* name,
                           const char* type, const char* caller);

/// The size of dbarts_sampler_spec at its first release.
constexpr std::size_t firstSpecSize =
  offsetof(dbarts_sampler_spec, sparseDensityThreshold) +
  sizeof(dbarts_sampler_spec::sparseDensityThreshold);

/// Errors on a response outside its kind's support (validateResponseSupport)
/// and on one whose \p trials, \p weights or fixed \p shape would have a row
/// draw more than bartcore::maximumCount Polya-Gamma units a sweep; \p trials
/// and \p weights are null for none. prepare() holds the rows it is given to
/// this. A caller that takes those rows of a larger data set holds the whole
/// of it first, with enforceBinaryWeightPolicy, or whether a bad row is
/// refused would turn on which rows were taken.
void validateWeightedResponse(bartcore::ResponseKind kind,
                              std::size_t numCategories, const double* y,
                              const double* trials, const double* weights,
                              double shape, std::size_t numObservations,
                              const char* caller);

/// A description's two predictor sets as the store reads them, with the
/// buffers the views point into.
struct PredictorViews {
  std::vector<bartcore::ColumnKind> kinds;
  std::vector<bartcore::xint_t> referenceCodes, testReferenceCodes;
  bartcore::PredictorSource x;
  bartcore::PredictorSource xTest; ///< no rows where there is no test set
};

/// A store built of a description's predictors, for several samplers to take
/// rows of, with the raw values of \p gatherColumns kept for their leaves.
/// Reads the spec's data fields and sparseDensityThreshold alone.
std::unique_ptr<bartcore::ColumnStore>
buildStore(const dbarts_sampler_spec& spec, const SpecExtension& extension,
           const std::vector<std::size_t>& gatherColumns, const char* caller);

/// A sampler in the making. prepare() does everything that can be known
/// without a random number and finish() the rest, so that a caller who draws
/// the chains' seeds from a stream of its own, between the two, draws none for
/// a description that prepare() refuses; what finish() refuses, as only the
/// engine can tell, comes after them. Every refusal is a Refusal, worded for
/// any caller and labeled with prepare's where its words name an entry; the
/// engine's own leaf, basis and sd errors (bartcore::LeafStandardizationError,
/// BasisScaleError, ForestSdUnitError) pass through finish() as they are.
class SamplerBuild {
public:
  /// Checks and translates \p spec and \p extension, copying the responses,
  /// weights and offsets into the buffers the sampler will borrow. Everything
  /// either names stays the caller's and is read again by finish().
  void prepare(const dbarts_sampler_spec* spec, const SpecExtension& extension,
               const char* caller);

  /// Makes the chains' generators, which is where the seeds are read, and then
  /// the sampler, with its moves and its test set. Call it once, after
  /// prepare().
  std::unique_ptr<dbarts_sampler_t> finish();

  /// What prepare() settled: the engine's options and the moves in force on
  /// each forest, the variance forest's last.
  const bartcore::SamplerOptions& options() const { return options_; }
  const std::vector<bartcore::MoveSettings>& forestMoves() const {
    return forestMoves_;
  }
  const bartcore::MoveSettings& varianceMoves() const {
    return varianceMoves_;
  }

private:
  bool isMultinomial() const {
    return spec_.family == DBARTS_FAMILY_MULTINOMIAL;
  }
  bool hasSeveralForests() const { return extension_.numForests > 0; }
  /// Whether y is an ordinal response in the header's levels, from 0, which the
  /// engine counts from 1.
  bool levelsCountFromZero() const {
    return facts_->support == bartcore::ResponseSupport::categoryIndex &&
           extension_.levelsCountFromOne == 0;
  }

  void readFamily();
  void readWeights();
  void readResponse();
  /// Refuses with \p message, under the caller's label, unless \p holds.
  void require(bool holds, const char* message) const;
  void refuseBadPriors() const;
  void refuseBadRun() const;
  void fillOptions();
  void fillMoves();
  void refuseSinglePrecision() const;
  void fillForests();
  void fillMultinomial();
  void refuseForestComposition() const;
  void adoptData();
  void makeGenerators();
  std::unique_ptr<bartcore::SamplerBase> createEngine();
  void installMoves();
  void installTestSet();

  dbarts_sampler_spec spec_ = DBARTS_SAMPLER_SPEC_INIT;
  SpecExtension extension_{};
  const char* caller_ = "";

  std::size_t numObservations_ = 0, numPredictors_ = 0, numTestRows_ = 0;
  PredictorViews views_;
  const double* weights_ = nullptr; ///< the spec's, or null where they drop
  /// What the engine's factories are asked for, unread by the multinomial one.
  bartcore::ResponseFamily family_ = bartcore::ResponseFamily::gaussian;
  /// The fixed facts of the kind of response fitted.
  const bartcore::ResponseFacts* facts_ = nullptr;
  bartcore::SamplerOptions options_;
  bartcore::AmplitudeSpec amplitude_;
  bartcore::MultinomialSpec multinomial_;
  /// Each forest's basis in the engine's row-major layout.
  std::vector<std::vector<double>> bases_;
  bartcore::MoveSettings moves_; ///< of every forest that states none
  std::vector<bartcore::MoveSettings> forestMoves_;
  bartcore::MoveSettings varianceMoves_;
  /// The sampler's holder, whose buffers the engine borrows.
  std::unique_ptr<dbarts_sampler_t> holder_;
};

/// prepare() and finish() together, for a caller whose seeds \p spec holds.
std::unique_ptr<dbarts_sampler_t>
buildSampler(const dbarts_sampler_spec* spec, const SpecExtension& extension,
             const char* caller);

} // namespace bartcore_bridge

#endif // SAMPLER_BUILD_HPP
