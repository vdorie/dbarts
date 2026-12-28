#ifndef BARTCORE_INTERRUPTED_HPP
#define BARTCORE_INTERRUPTED_HPP

// The exception a call stopped by its interrupt poll leaves by. Standard
// library only, so the bridge's exception conversion can name the type without
// compiling the engine.

#include <stdexcept>

namespace bartcore {

/// Thrown by a prediction, a prior draw or a warm start whose poll said that
/// the user asked it to stop, once every worker has joined: such a call has no
/// partial answer for a caller to read, so it returns none. A run, which has
/// more than one way to stop early, returns true instead (Sampler::run).
/// what() is the sentence a caller shows.
struct Interrupted : std::runtime_error {
  using std::runtime_error::runtime_error;
};

} // namespace bartcore

#endif // BARTCORE_INTERRUPTED_HPP
