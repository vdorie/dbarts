#ifndef CAPTURED_ERROR_HPP
#define CAPTURED_ERROR_HPP

// What is kept of a C++ exception once it is caught: the one place an
// exception's type becomes a dbarts_status. No R in it.

#include <cstddef> // size_t
#include <utility> // forward

#include <dbarts/dbarts.h> // dbarts_status

#include "bartcore/sweep_check.hpp" // NonFiniteQuantity

#include "host.hpp" // PendingJump

namespace bartcore_bridge {

/// A failed call's status and message, copied out of the exception that carried
/// them. The message is sized as R's own error buffer, so a refusal naming a
/// long column name is cut only where Rf_error itself would cut it (at
/// options("warning.length"), at most 8170 bytes); a fixed buffer rather than
/// an allocation, since this path is already failing and must not leave an
/// owner for a raise to skip.
struct CapturedError {
  dbarts_status status = DBARTS_OK; ///< negative once something failed
  char message[8192] = "";
  /// Set where the failure was a Refusal, whose words are already the whole
  /// message, so a raise adds no label to them.
  bool refused = false;
  /// Set where the message is the C++ library's own for an allocation it could
  /// not make, which says less than the status's words do.
  bool libraryWords = false;
  /// Set where status is DBARTS_INTERRUPTED and what stopped the work was an
  /// error raised while polling (bartcore_host::pollError), the message its
  /// own.
  bool pollError = false;
  /// The sweep check's fields, read where status is DBARTS_NOT_FINITE
  /// (bartcore::NonFiniteSweep).
  std::size_t chainIndex = 0;
  std::size_t sweep = 0;
  bool grow = false;
  bartcore::NonFiniteQuantity quantity = bartcore::NonFiniteQuantity::none;

  bool failed() const { return status < 0; }
};

/// Fills \p into from the exception being handled, everything it held before
/// replaced. Call it only from a catch block.
void captureCurrentException(CapturedError& into) noexcept;

/// This thread's record of the last flat C API call on it that returned a
/// negative status, which dbarts_lastErrorMessage reads; defined beside the
/// entries (C_interface.cpp).
CapturedError& lastFailure();

/// Runs \p body, recording a C++ exception escaping it in \p into instead of
/// letting it out, and returns whether none did. An exception must never cross
/// into the frames of a C caller, R's own among them: they run no destructors,
/// and nothing above catches, so the session aborts.
///
/// The message is copied out and the handler LEFT before any caller raises: a
/// longjmp out of a live catch block would strand the exception on the
/// thread's caught-exception stack, so the raise happens where nothing is in
/// flight and every owner the unwind reached is already gone. A PendingJump is
/// not an error and passes straight through, to the entry point that resumes
/// it.
template <typename Body>
bool captureExceptions(CapturedError& into, Body&& body) {
  try {
    std::forward<Body>(body)();
    return true;
  } catch (const bartcore_host::PendingJump&) {
    throw;
  } catch (...) {
    captureCurrentException(into);
    return false;
  }
}

} // namespace bartcore_bridge

#endif // CAPTURED_ERROR_HPP
