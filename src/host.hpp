#ifndef HOST_HPP
#define HOST_HPP

// What the shared code asks of the program it runs in, and one unit per build
// answers: host_r.cpp in the R package, standalone/host_standalone.cpp in a
// build without R. A binding for another language supplies its own.

struct dbarts_sampler_t;

namespace bartcore_host {

/// A jump of the surrounding language's own - R's longjmp out of an error -
/// caught at the call it left and carried as a C++ exception, so every frame
/// between that call and the entry unwinds with its destructors. A longjmp
/// cannot be undone, which is why it is caught at the call and not at the
/// entry. The token is the build unit's, for resumeJump alone. It is not an
/// error: whoever catches one resumes the jump, once its handler is left.
struct PendingJump {
  void* token;
};

/// Takes up the jump \p token was caught from. The caller has left every catch
/// block and holds no object with a destructor.
[[noreturn]] void resumeJump(void* token);

/// Runs call(data), a jump out of it thrown as a PendingJump. Only on the
/// thread that entered the library, the one whose jumps can be caught. \p call
/// lets no C++ exception out.
void callProtected(void (*call)(void* data), void* data);

/// Whether the user asked for the work under way to stop: the poll a run, a
/// prediction, a prior draw and a warm start are handed, called on the thread
/// that entered the library. Under R it answers false on any thread but R's own.
bool userInterrupted();

/// Where the last poll that answered true was stopped by an error raised while
/// polling (a time limit), that error's words; null where it was an interrupt.
const char* pollError();

/// Gives the warnings the last run of \p sampler left due (slowCountWarningDue
/// and its siblings). Under R one may become an error and jump, so neither this
/// nor its caller holds anything with a destructor. Throws nothing: it is
/// called outside the entry's guard.
void warnAfterRun(dbarts_sampler_t& sampler);

} // namespace bartcore_host

#endif // HOST_HPP
