#ifndef REFUSAL_HPP
#define REFUSAL_HPP

// How the code shared by every surface says no: an exception, so it needs no R
// header and unwinds the frames it leaves.

#include <stdexcept> // invalid_argument
#include <string>

#include <dbarts/dbarts.h> // dbarts_status

namespace bartcore_bridge {

/// A call refused by a check both surfaces share: the message a user reads,
/// whole, and the status the flat C API's table gives the refusal. UNSUPPORTED
/// says the sampler can never do what was asked, INVALID_ARGUMENT that this
/// call cannot. An entry's guard turns one into the surface's own error with
/// nothing added to its words (callRaisingExceptions).
class Refusal : public std::invalid_argument {
public:
  Refusal(dbarts_status status, const std::string& message)
    : std::invalid_argument(message), status_(status) {}

  dbarts_status status() const noexcept { return status_; }

private:
  dbarts_status status_;
};

/// Throws a Refusal of \p status whose message is \p format filled as printf
/// fills it.
[[noreturn, gnu::format(printf, 2, 3)]]
void refuse(dbarts_status status, const char* format, ...);

} // namespace bartcore_bridge

#endif // REFUSAL_HPP
