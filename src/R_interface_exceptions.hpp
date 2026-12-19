#ifndef R_INTERFACE_EXCEPTIONS_HPP
#define R_INTERFACE_EXCEPTIONS_HPP

// How a C++ exception becomes an R error at the package's entrances, and how a
// flat C API entry is refused during its sampler's own run. Kept apart from the
// bridge internals so the registration tables can apply both without compiling
// the engine.

#include <cstddef>     // size_t
#include <cstdio>      // snprintf
#include <exception>   // exception
#include <type_traits> // is_same_v, is_void_v
#include <utility>     // forward

#include <external/Rinternals.h> // SEXP, R_ContinueUnwind, Rf_error

#include <dbarts/dbarts.h> // dbarts_sampler, DBARTS_INVALID_ARGUMENT

#include "bartcore/sweep_check.hpp" // NonFiniteSweep

#include "refusal.hpp" // Refusal

namespace bartcore_bridge {

/// R's continuation for an error longjmp caught at the LEAF that raised it -
/// today the one call out to a consumer's code, a registered draw callback.
/// R_UnwindProtect's cleanup throws this instead of letting R resume the jump,
/// so every C++ frame between that leaf and the entry point unwinds with its
/// destructors, and the entry point resumes the jump with R_ContinueUnwind.
///
/// A longjmp cannot be undone, which is why the protection sits at the leaf
/// rather than at the entry: an entry-level R_UnwindProtect would catch the
/// jump only after the frames beneath it were already abandoned.
struct UnwindJump {
  SEXP continuation;
};

/// The process's one unwind continuation, created and preserved on first use.
/// R fills it on the jump and R_ContinueUnwind consumes it immediately, and
/// only the thread that entered a run ever installs the protection, so one
/// token serves every entrance without per-call allocation or protection-stack
/// bookkeeping.
inline SEXP unwindContinuation() {
  static SEXP token = []() -> SEXP {
    SEXP made = R_MakeUnwindCont();
    R_PreserveObject(made);
    return made;
  }();
  return token;
}

/// A failed call's message, copied out of the exception that carried it. Sized
/// as R's own error buffer, so a message, a refusal naming a long column name
/// among them, is cut only where Rf_error itself would cut it (at
/// options("warning.length"), at most 8170 bytes); a fixed buffer rather than
/// an allocation, since this path is already failing and must not leave an
/// owner for the raise to skip.
struct CapturedError {
  char message[8192];
  bool failed = false;
  /// Set where the failure was a Refusal, whose words are already the whole
  /// message, so the raise adds no label to them.
  bool refused = false;
  /// Set where the failure was the sweep check's (bartcore::NonFiniteSweep),
  /// whose fields follow: the entries a fit's runs pass through raise it as
  /// R's classed condition rather than a plain error (stopNonFiniteSweep).
  bool nonFiniteSweep = false;
  std::size_t chainIndex = 0;
  std::size_t sweep = 0;
  bool grow = false;
  bartcore::NonFiniteQuantity quantity = bartcore::NonFiniteQuantity::none;
};

/// Runs \p body, recording a C++ exception escaping it in \p into instead of
/// letting it out. An exception must never cross into R's own C frames - they
/// run no destructors and keep context bookkeeping an unwind past them
/// abandons, and nothing above catches, so the session aborts.
///
/// The message is copied out and the handler LEFT before any caller raises: a
/// longjmp out of a live catch block would strand the exception on the
/// thread's caught-exception stack, so the raise happens where nothing is in
/// flight and every owner the unwind reached is already gone. An UnwindJump is
/// NOT an error and passes straight through: it belongs to the entry point,
/// which resumes the jump it carries.
template <typename Body>
void captureExceptions(CapturedError& into, Body&& body) {
  try {
    body();
  } catch (const UnwindJump&) {
    throw;
  } catch (const Refusal& error) {
    std::snprintf(into.message, sizeof(into.message), "%s", error.what());
    into.failed = true;
    into.refused = true;
  } catch (const bartcore::NonFiniteSweep& error) {
    std::snprintf(into.message, sizeof(into.message), "%s", error.what());
    into.failed = true;
    into.nonFiniteSweep = true;
    into.chainIndex = error.chainIndex;
    into.sweep = error.sweep;
    into.grow = error.grow;
    into.quantity = error.quantity;
  } catch (const std::exception& error) {
    std::snprintf(into.message, sizeof(into.message), "%s", error.what());
    into.failed = true;
  } catch (...) {
    std::snprintf(into.message, sizeof(into.message), "unknown C++ exception");
    into.failed = true;
  }
}

/// Runs \p body with every C++ outcome turned into the R one: an escaping
/// exception becomes an R error carrying its message, after "caller: " when
/// \p caller is not null, and an UnwindJump resumes the jump it carries. A
/// Refusal takes no label: the check that threw it wrote the message a user
/// reads, which names the entry where it is meant to. Both are raised once the
/// handler is left and every frame beneath has unwound, so the owners in those
/// frames are freed and nothing is in flight at the longjmp.
///
/// This is the one conversion on the R side. Every .Call entry is registered
/// through GuardedEntry and every flat C API entry through GuardedApiEntry,
/// which run the entry under it, and unwindProtect runs its closure under it,
/// because R_UnwindProtect is itself a C frame. A caller that must act between
/// the failure and the raise (free a buffer by hand, hand back R's stream,
/// release a sampler left part-way, add context to the message) still captures
/// for itself and raises after.
template <typename Body>
void callRaisingExceptions(const char* caller, Body&& body) {
  SEXP continuation = NULL;
  CapturedError error;
  try {
    captureExceptions(error, std::forward<Body>(body));
  } catch (const UnwindJump& jump) {
    continuation = jump.continuation;
  }
  if (continuation != NULL) R_ContinueUnwind(continuation); // does not return
  if (!error.failed) return;
  if (caller != NULL && !error.refused)
    Rf_error("%s: %s", caller, error.message);
  Rf_error("%s", error.message);
}

/// The unlabeled form for a body returning a SEXP, which it hands back.
template <typename Body>
SEXP callRaisingExceptions(Body&& body) {
  SEXP result = R_NilValue;
  callRaisingExceptions(NULL, [&]() { result = body(); });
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

/// An entry point's name as a template argument, so the flat C API's guard
/// can label its error without the entry passing one.
template <std::size_t N>
struct EntryName {
  char text[N];
  constexpr EntryName(const char (&name)[N]) {
    for (std::size_t i = 0; i < N; ++i) text[i] = name[i];
  }
};

/// Whether a flat C API entry's return value is a capability status, the one
/// channel a refusal can be read from. An entry not specialized true is refused
/// by the run's error, so a missing line loses the status and never the refusal.
template <auto Entry>
inline constexpr bool returnsStatus = false;

/// Refuses the entry being called on \p sampler where that sampler's own run is
/// in flight, on any thread, returning whether it did. An entry with no status
/// is recorded in the sampler under \p recordAs, for the run to raise; null
/// records nothing. False on a null sampler and one whose engine was released.
bool refuseDuringRun(const dbarts_sampler* sampler, const char* recordAs);

/// The sampler an entry of these arguments is called on, its first; null for
/// one that takes none.
inline const dbarts_sampler* samplerArgument() { return nullptr; }
template <typename... Rest>
const dbarts_sampler* samplerArgument(const dbarts_sampler* sampler,
                                      const Rest&...) {
  return sampler;
}

/// The registration form of a flat C API entry \p Entry, named \p Name: the
/// same signature, refused during its sampler's own run before the body reads
/// an argument (refuseDuringRun), and the body run under callRaisingExceptions
/// labeled with the name, so an exception escaping any entry becomes an R error
/// naming it and carrying its what(), a Refusal one carrying its what() alone.
/// A compiled consumer calls an entry from
/// its own frames, which no exception may cross. A value-returning entry that
/// raises returns nothing, the raise being a jump; this is where an engine
/// reporting errors without R would return a negative status and keep the
/// message instead.
template <auto Entry, EntryName Name, typename Signature = decltype(Entry)>
struct GuardedApiEntry;

template <auto Entry, EntryName Name, typename Result, typename... Args>
struct GuardedApiEntry<Entry, Name, Result (*)(Args...)> {
  static Result call(Args... args) {
    constexpr bool hasStatus = returnsStatus<Entry>;
    static_assert(!hasStatus || std::is_same_v<Result, int>,
                  "a capability status is returned as an int");
    if (refuseDuringRun(samplerArgument(args...),
                        hasStatus ? NULL : Name.text)) {
      if constexpr (hasStatus) return DBARTS_INVALID_ARGUMENT;
      else return Result();
    }
    if constexpr (std::is_void_v<Result>) {
      callRaisingExceptions(Name.text, [&]() { Entry(args...); });
    } else {
      Result result{};
      callRaisingExceptions(Name.text, [&]() { result = Entry(args...); });
      return result;
    }
  }
};

} // namespace bartcore_bridge

#endif // R_INTERFACE_EXCEPTIONS_HPP
