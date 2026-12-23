#ifndef R_INTERFACE_BARTCORE_COMMON_HPP
#define R_INTERFACE_BARTCORE_COMMON_HPP

// The SEXP-facing half of what the R interface (R_interface_bartcore.cpp) and
// the flat C API (C_interface.cpp) share: what takes, returns or raises
// something of R's. The half with no R in it is bridge_core.hpp. Definitions
// live in R_interface_bartcore.cpp.

#include <atomic>    // atomic
#include <cstddef>   // size_t
#include <cstdint>   // uint64_t
#include <exception> // exception_ptr
#include <thread>    // this_thread

#include <external/Rinternals.h> // SEXP

#include <dbarts/dbarts.h> // dbarts_draw

#include "bartcore/bartcore.hpp"

#include "bridge_core.hpp"
#include "R_interface_exceptions.hpp"

namespace bartcore_bridge {

/// Arms a hook's unwind protection for the length of one run, and disarms it
/// however the run ends. An entry point that constructs this promises to catch
/// UnwindJump and resume the jump with R_ContinueUnwind; one that does not
/// leaves its callbacks unprotected, which is the behavior a registered
/// callback had before this existed.
///
/// It does not nest: a run entered on the same sampler from inside its run is
/// refused, and never arms this hook, only one of its own.
class DrawCallbackProtection {
public:
  explicit DrawCallbackProtection(ShippedDrawHook& hook) : hook_(hook) {
    hook_.protectedThread = std::this_thread::get_id();
  }
  ~DrawCallbackProtection() { hook_.protectedThread = std::thread::id(); }
  DrawCallbackProtection(const DrawCallbackProtection&) = delete;
  DrawCallbackProtection& operator=(const DrawCallbackProtection&) = delete;

private:
  ShippedDrawHook& hook_;
};

/// One call of \p hook's callback under R_UnwindProtect: the LEAF, and the only
/// place a jump out of a callback can still be turned into a C++ unwind.
/// Costs one setjmp per saved draw and allocates nothing (the continuation
/// is the process's own), which is why it is installed only where a callback
/// is registered and the call is on the run's own thread.
inline int callProtected(ShippedDrawHook& hook, const dbarts_draw* draw) {
  struct Frame {
    ShippedDrawHook* hook;
    const dbarts_draw* draw;
    int result;
    std::exception_ptr thrown;
  } frame{&hook, draw, 0, {}};
  R_UnwindProtect(
    [](void* p) -> SEXP {
      Frame& held = *static_cast<Frame*>(p);
      // A C++ exception out of the callback - a host using Rcpp::stop, say -
      // must not cross R_UnwindProtect's own frame: R runs no destructor
      // there, so its unwind context would be abandoned on R_GlobalContext
      // pointing into a dead stack frame. Held here and rethrown once that
      // frame has returned, where the entry converts it to an R error.
      try {
        held.result = held.hook->fn(held.hook->context, held.draw);
      } catch (...) {
        held.thrown = std::current_exception();
      }
      return R_NilValue;
    }, &frame,
    [](void*, Rboolean jumped) {
      if (jumped) throw UnwindJump{unwindContinuation()};
    }, &frame,
    unwindContinuation());
  if (frame.thrown) std::rethrow_exception(frame.thrown);
  return frame.result;
}

/// The adapter itself: one per-draw stack copy into the shipped layout, which
/// is what keeps the engine header-agnostic. It allocates nothing and takes no
/// lock - it runs on whichever worker thread owns the chain - and hands the
/// callback's return straight back to the engine, where nonzero aborts. It is
/// also where an error raised by the callback is caught, on the one thread
/// that may catch it (callProtected).
inline int shippedDrawTrampoline(void* context,
                                 const bartcore::DrawInfo* info) {
  ShippedDrawHook& hook = *static_cast<ShippedDrawHook*>(context);
  dbarts_draw draw;
  fillShippedDraw(draw, *info);
  // one predictable comparison on the hot path, and the protected arm only
  // where an entry armed this hook and the call is on that entry's own thread
  if (std::this_thread::get_id() != hook.protectedThread)
    return hook.fn(hook.context, &draw);
  return callProtected(hook, &draw);
}

/// The engine-facing form of \p hook, empty while nothing is registered. It
/// borrows \p hook, so it must not outlive it: the sampler owns the flat-C
/// route's, and the run call's own frame owns the R route's.
inline bartcore::DrawHook engineHook(ShippedDrawHook& hook) {
  if (hook.fn == nullptr) return bartcore::DrawHook();
  return bartcore::DrawHook{shippedDrawTrampoline, &hook, hook.channels};
}

/// Parses the R specification objects, builds the per-chain rngs (drawing
/// through R's stream when unseeded), and creates the sampler; prints the
/// initial summary under a verbose control. Raises R errors on invalid
/// specifications after cleaning up. \p activeExpr is the active-row mask the
/// caller installs once the sampler is built, R_NilValue for none, read only
/// for the rows a numeric column's scale is taken over; \p tooFewUnits is
/// SamplerOptions::tooFewUnitsIn, the host having counted its units.
BartcoreHolder* createHolder(SEXP controlExpr, SEXP modelExpr, SEXP dataExpr,
                             const char* familyName, SEXP activeExpr,
                             bool tooFewUnits = false);

/// The complete sampler state as a serializable R object of class
/// "bartcoreState"; unprotected on return.
SEXP storeState(bartcore::SamplerBase& sampler);

/// Restores a state object into a sampler of matching shape; raises R
/// errors on malformed or inconsistent states. currentPredictors is the
/// call-time predictor matrix a column whose grid is replaced re-quantizes
/// from (data@x, or the retained creation spec's @x); null for CSC/mixed
/// stores and for an install that replaces no grid. adoptStoreCapacity
/// lets the state's saved-tree capacity replace the sampler's once the state
/// is accepted, the re-creation path's need. force and gridDiffers are
/// Sampler::setState's: gridDiffers, which must not be null, reports an
/// install onto points or weights other than the state records.
/// levelOrderExpr reorders each forest's coefficients before the install:
/// NULL, or a list with, per forest, NULL or the stored position, from one, of
/// the coefficient each of the forest's positions takes.
/// Returns whether the state was installed: false only without force, for a
/// state a tree of which would have to be changed, the sampler untouched.
bool setState(bartcore::SamplerBase& sampler, SEXP stateExpr,
              const double* currentPredictors, bool adoptStoreCapacity,
              bool force, bool* gridDiffers, SEXP levelOrderExpr);

/// A data.frame of tree structure over 0-based index arrays; unprotected on
/// return. Reads saved trees unless useLiveTrees (sample indices are then
/// ignored); newdata, when non-null, is a borrowed predictor view - dense or
/// CSC-backed - whose newdataNumRows rows replay for the n column. Only the
/// dense flavor is materialized, and its caller already had it.
/// trainingReplay supplies the training predictors the saved
/// trees replay when no newdata is given (the engine keeps no matrix): the
/// caller passes the current data@x, or null to leave saved-tree counts
/// unpopulated. caller labels range errors.
SEXP getTrees(bartcore::SamplerBase& sampler, const std::size_t* chainIndices,
              std::size_t numChainIndices, const std::size_t* sampleIndices,
              std::size_t numSampleIndices, const std::size_t* treeIndices,
              std::size_t numTreeIndices, bool useLiveTrees,
              const bartcore::PredictorSource* newdata,
              std::size_t newdataNumRows, const double* trainingReplay,
              std::size_t trainingReplayNumRows, std::size_t forestIndex,
              const char* caller);

/// The interrupt poll both run routes hand the engine: R_CheckUserInterrupt
/// under R_ToplevelExec, so a pending interrupt is reported rather than
/// longjmped and the sampler can join its workers before it is raised. An
/// error that check raises (a time limit) is kept and re-raised by
/// raiseInterrupt as an error, with its own message.
/// Main R thread only. While interruptAfterPolls is armed at N > 0 the Nth poll
/// reports an interrupt without touching R's signal state and disarms it.
bool userInterrupted();

/// Raises R's interrupt condition after a run the poll canceled, by
/// evaluating the namespace's signalInterrupt, which signals a condition of
/// class c("interrupt", "condition") and, if no handler takes it, does what an
/// unhandled interrupt does and takes the first restart among "browser",
/// "tryRestart" and "abort". When the poll's jump was an error instead, raises
/// that error. Does not return. Like Rf_error it jumps, so the caller
/// has joined every worker and left no object with a destructor in its frame.
[[noreturn]] void raiseInterrupt();

/// The test hook userInterrupted counts down; process-wide, so a test that
/// arms it resets it to 0 whatever the arm's outcome.
extern std::atomic<int> interruptAfterPolls;

/// Attaches the last run's slow order counts to \p target as a named double
/// vector on its "slow.count" attribute, absent when no count was slow; R
/// warns from it (warnOnSlowCount).
void attachSlowCountTally(SEXP target, const bartcore::SamplerBase& sampler);

/// The close calls of every chain of \p sampler since it started, summed.
std::uint64_t totalCloseCalls(const bartcore::SamplerBase& sampler);

/// Attaches \p closeCalls to \p target as its "close.calls" attribute,
/// absent when there were none; R warns from it (warnOnCloseCalls).
void attachCloseCalls(SEXP target, std::uint64_t closeCalls);

/// Attaches the last run's chains whose k grew without bound to \p target as
/// its "k.diverged" attribute, a list of the chains counted from 1, the number
/// of chains and the degrees of freedom of k's prior, where any chain did and
/// \p holder has not reported them under the k priors in force; marks them
/// reported. Returns whether it attached them; R warns from them
/// (warnOnKDivergence).
bool attachKDivergence(SEXP target, BartcoreHolder& holder);

/// What the sweep check reported, carried by \p error (captureExceptions), as
/// an empty list whose "nonfinite.sweep" attribute holds the message, the
/// chain counted from 1, the sweep, whether it was a grow sweep and the
/// quantity's name; the R entries return it and R raises from it
/// (stopNonFiniteSweep), with the call of the function the user called.
SEXP nonFiniteSweepCarrier(const CapturedError& error);

/// The same report raised as R's classed condition with no call, by
/// evaluating stopNonFiniteSweep in the dbarts namespace. Does not return;
/// like Rf_error it jumps, so the caller has left nothing live in its frame.
[[noreturn]] void raiseNonFiniteSweep(const CapturedError& error);

/// The augmentation distribution an entry point selects, and the ONLY thing
/// the augmentation dispatch keys on. Deliberately not ResponseFamily: a
/// Student-t residual distribution rides the gaussian family, so it has no
/// family of its own and inside a family-keyed switch would be
/// indistinguishable from a plain gaussian response - which draws no
/// augmentation variable at all. TOTAL over the distributions
/// drawAugmentation and computeWorkingResponse implement, and every switch
/// over it names every enumerator with NO default arm, so a distribution
/// added without one fails the build rather than taking some other
/// distribution's reading silently.
#define BARTCORE_AUGMENTATION_DISTRIBUTION_LIST(X) \
  X(probit) X(logistic) X(ordinal) X(aft) X(nbinom) X(studentT)
enum class AugmentationDistribution {
#define BARTCORE_AUGMENTATION_DISTRIBUTION_ENUMERATOR(name) name,
  BARTCORE_AUGMENTATION_DISTRIBUTION_LIST(
    BARTCORE_AUGMENTATION_DISTRIBUTION_ENUMERATOR)
#undef BARTCORE_AUGMENTATION_DISTRIBUTION_ENUMERATOR
};

/// Derived from the list above, so it cannot drift from it: every site that
/// enumerates the distributions asserts on this count, which is what turns
/// adding one into a build failure at each site rather than a warning or
/// nothing at all.
#define BARTCORE_AUGMENTATION_DISTRIBUTION_COUNT(name) +1
inline constexpr int numAugmentationDistributions =
  0 BARTCORE_AUGMENTATION_DISTRIBUTION_LIST(
    BARTCORE_AUGMENTATION_DISTRIBUTION_COUNT);
#undef BARTCORE_AUGMENTATION_DISTRIBUTION_COUNT

/// What one per-observation augmentation step reads, from either surface. fit
/// is the location WITHOUT the offset - the engine's own totalFits convention -
/// so the linear predictor psi = fit + offset is formed inside and a null
/// offset is zero; a working response reads its latent through the same member.
/// For nbinom fit + offset is the log mean, so its distribution reads psi - log
/// shape and its working response adds log shape back.
/// weights are the logistic counts (null is unit, 0 a row with no weight),
/// ordinalThresholds the ordinal's K - 1, and the three scalars are read only
/// by the distribution that names them.
struct AugmentationInputs {
  std::size_t numObservations;
  const double* fit;
  const double* y;
  const double* weights;
  const double* offset;
  const double* ordinalThresholds;
  std::size_t numOrdinalThresholds;
  double sigma;
  double shape;
  double df;
};

/// The R surface's boundary into the enum: the distribution a family name
/// selects, one of "probit", "logistic", "ordinal", "aft", "nbinom" and
/// "student". Errors on any other name, naming it. The flat C API has its
/// own boundary, mapping its family tokens straight onto distributions, so
/// no surface reaches a dispatch through a family value.
AugmentationDistribution augmentationDistribution(const char* name);

/// The family arm validateResponseSupport states a distribution's response
/// support with. Only a support statement - never a dispatch key: studentT
/// answers gaussian because a Student-t response is unconstrained, exactly
/// as a gaussian one is, not because the two share a distribution.
bartcore::ResponseFamily supportFamily(AugmentationDistribution distribution);

/// True where the drawn latent is a PRECISION weighting its row rather than a
/// location standing in for the response, which is what dbarts_sampler_
/// getLatents reports per family and what the R helper stamps its result with.
bool distributionDrawsPrecision(AugmentationDistribution distribution);

/// True where the drawn latent is Polya-Gamma: the rows drawn by the rule a
/// sampler draws a marked row by (PolyaGammaRows).
bool distributionDrawsPolyaGamma(AugmentationDistribution distribution);

/// One draw per observation into result, each the distribution its engine site
/// draws, a logistic row of weight 0 taking 0 with no draw: main R thread
/// only, and R's stream is read and written back here rather than by the
/// caller. The generator of a Polya-Gamma draw
/// (distributionDrawsPolyaGamma) must be a Mersenne Twister whatever R's kind,
/// so one is made for the call and seeded by one number of R's stream; every
/// other distribution draws R's stream itself. caller labels the error a
/// generator that cannot be created raises; every argument the distribution
/// reads is the caller's to have validated. widen, 0 but in tests, provokes
/// close calls (LatentTestSettings). Returns the Polya-Gamma close calls, each
/// drawn again. Raises R's interrupt when one lands in a Polya-Gamma draw, with
/// R's stream already written back.
std::uint64_t drawAugmentation(AugmentationDistribution distribution,
                               const AugmentationInputs& in, double widen,
                               double* result, const char* caller);

/// The quantity a host regresses on given the drawn latent, read off the same
/// engine sites: a Polya-Gamma distribution divides its kappa by the drawn
/// precision, Student-t regresses on y (its latent weights the row instead),
/// and a location distribution on the latent - each less the offset. A logistic
/// row of weight 0, whose kappa and latent are both 0, gives minus the offset.
/// Draws nothing.
void computeWorkingResponse(AugmentationDistribution distribution,
                            const AugmentationInputs& in, const double* latent,
                            double* result);

} // namespace bartcore_bridge

#endif // R_INTERFACE_BARTCORE_COMMON_HPP
