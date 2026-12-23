#ifndef R_INTERFACE_EXCEPTIONS_HPP
#define R_INTERFACE_EXCEPTIONS_HPP

// How a C++ exception becomes an R error at the package's .Call entrances.
// Kept apart from the bridge internals so the registration table can apply it
// without compiling the engine.

#include <external/Rinternals.h> // SEXP, Rf_error

#include "captured_error.hpp" // captureExceptions

namespace bartcore_bridge {

/// Runs \p body, which returns a SEXP, and hands it back, an exception escaping
/// it raised as an R error carrying its message, once the handler is left and
/// every frame beneath has unwound, so the owners in those frames are freed and
/// nothing is in flight at the longjmp.
///
/// This is the one conversion on the R side. Every .Call entry is registered
/// through GuardedEntry, which runs the entry under it, and unwindProtect runs
/// its closure under it, because R_UnwindProtect is itself a C frame. A caller
/// that must act between the failure and the raise (free a buffer by hand, hand
/// back R's stream, release a sampler left part-way, add context to the
/// message) still captures for itself and raises after.
template <typename Body>
SEXP callRaisingExceptions(Body&& body) {
  SEXP result = R_NilValue;
  CapturedError error;
  captureExceptions(error, [&]() { result = body(); });
  if (error.failed()) Rf_error("%s", error.message);
  return result;
}

/// The registration form of a .Call entry \p Entry: the same signature, the
/// body run under callRaisingExceptions. R calls an entry from its own C
/// frames, so an exception that reached them would abort the session; wrapping
/// at registration rather than in each body is what makes "no exception
/// leaves a .Call entry" hold for every entry, the ones added later included.
/// Costs one handler per call, which takes nothing on the path that does not
/// throw.
template <auto Entry>
struct GuardedEntry;

template <typename... Args, SEXP (*Entry)(Args...)>
struct GuardedEntry<Entry> {
  static SEXP call(Args... args) {
    return callRaisingExceptions([&]() -> SEXP { return Entry(args...); });
  }
};

} // namespace bartcore_bridge

#endif // R_INTERFACE_EXCEPTIONS_HPP
