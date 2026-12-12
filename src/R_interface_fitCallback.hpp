#ifndef R_INTERFACE_FIT_CALLBACK_HPP
#define R_INTERFACE_FIT_CALLBACK_HPP

// The compiled fit callback that bart() and a sampler's run take from R
// (dbarts_fit_callback, dbarts.h): the check of its pointer, the channels it
// names, and the record of one run that the bridge's wrapper writes through.

#include <cstddef> // size_t
#include <vector>

#include <external/Rinternals.h> // SEXP

#include <dbarts/dbarts.h> // dbarts_draw, dbarts_fit_callback

#include "R_interface_exceptions.hpp" // CapturedError

extern "C" {

/// Raises the refusal of \p callback where it is not a compiled fit callback
/// this dbarts can call, and of \p channels where it names anything but the
/// draw's channels (fitCallbackChannels); returns NULL otherwise. R calls it
/// once, where the arguments are given, before a sampler is built or run.
SEXP bartcore_checkFitCallback(SEXP callback, SEXP channels);

/// Test-only: the pointer to the test callback \p kind names, one of each kind
/// the check meets (callbackTest.cpp).
SEXP bartcore_testFitCallback(SEXP kind);

/// Test-only: the error of a run of the callback whose calls fail on chain 2
/// and then on chain 1, which names the lower chain (callbackTest.cpp).
SEXP bartcore_testFitCallbackFailure(void);

}

namespace bartcore_bridge {

/// The dbarts_draw_channel flags \p namesExpr names: every channel
/// (DBARTS_DRAW_ALL) for NULL, else those of a character vector of
/// dbarts_draw's channel fields, "varianceFits" and "varianceTestFits" naming
/// the one variance flag. Raises the refusal of anything else.
unsigned int fitCallbackChannels(SEXP namesExpr);

/// One run of a compiled fit callback, checked by bartcore_checkFitCallback
/// where it was given: the user's function and context, where its values go,
/// and each chain's first failure. It lives in the run's frame and is the
/// context of call(), the dbarts_draw_callback the run registers; built on the
/// main thread, it is read by every worker and written only in its own chain's
/// failure slot, so it needs no lock.
class FitCallbackRun {
public:
  /// The run of the callback in \p pointerExpr, an external pointer the check
  /// accepted, writing \p length values per draw into \p values, which holds
  /// length x numSamples x numChains doubles, chain slowest. \p firstDraw is
  /// the index in the fit of the run's first kept draw, added to drawIndex in
  /// what the callback sees and in its errors. Raises nothing.
  FitCallbackRun(SEXP pointerExpr, std::size_t length, double* values,
                 std::size_t numSamples, std::size_t numChains,
                 std::size_t firstDraw);

  /// The registered dbarts_draw_callback, its context a FitCallbackRun: calls
  /// the user's function on the draw with its place in the values, and returns
  /// -1, which stops the run, where that function returns nonzero or throws,
  /// writing the error that names which into the chain's failure slot.
  static int call(void* context, const dbarts_draw* draw) noexcept;

  /// Copies the error of the lowest chain whose call failed into \p into,
  /// leaving it unset where none did, and frees the failure slots, so a raise
  /// after it leaks nothing.
  void takeFailure(CapturedError& into);

private:
  /// Writes the error of a failure at \p draw into its chain's slot unless the
  /// chain already failed: a return of \p status, or a throw where \p what,
  /// its message, is not NULL. Allocates nothing. Returns -1.
  int recordFailure(const dbarts_draw& draw, int status,
                    const char* what) noexcept;

  dbarts_fit_callback function_;
  void* context_;
  std::size_t length_;
  double* values_;
  std::size_t numSamples_;
  std::size_t firstDraw_;
  std::vector<CapturedError> failures_;
};

} // namespace bartcore_bridge

#endif // R_INTERFACE_FIT_CALLBACK_HPP
