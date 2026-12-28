#include "captured_error.hpp"

#include <cstdio>    // snprintf
#include <new>       // bad_alloc
#include <stdexcept> // invalid_argument, length_error, logic_error
#include <typeinfo>  // typeid

#include "bartcore/interrupted.hpp"
#include "refusal.hpp"

namespace bartcore_bridge {

void captureCurrentException(CapturedError& into) noexcept {
  into = CapturedError();
  const auto take = [&into](dbarts_status status, const char* message) {
    into.status = status;
    std::snprintf(into.message, sizeof into.message, "%s", message);
  };
  // a handler comes before those of the types it derives from
  try {
    throw;
  } catch (const Refusal& error) {
    take(error.status(), error.what());
    into.refused = true;
  } catch (const bartcore::NonFiniteSweep& error) {
    take(DBARTS_NOT_FINITE, error.what());
    into.chainIndex = error.chainIndex;
    into.sweep = error.sweep;
    into.grow = error.grow;
    into.quantity = error.quantity;
  } catch (const bartcore::Interrupted& error) {
    const char* const pollError = bartcore_host::pollError();
    take(DBARTS_INTERRUPTED, pollError != nullptr ? pollError : error.what());
    into.pollError = pollError != nullptr;
  } catch (const std::bad_alloc& error) {
    take(DBARTS_OUT_OF_MEMORY, error.what());
    // the engine derives from both of these to say more
    into.libraryWords = typeid(error) == typeid(std::bad_alloc) ||
                        typeid(error) == typeid(std::bad_array_new_length);
  } catch (const std::length_error& error) {
    take(DBARTS_OUT_OF_MEMORY, error.what());
    into.libraryWords = typeid(error) == typeid(std::length_error);
  } catch (const std::logic_error& error) {
    // invalid_argument, domain_error and out_of_range among them
    take(DBARTS_INVALID_ARGUMENT, error.what());
  } catch (const std::exception& error) {
    take(DBARTS_FAILED, error.what());
  } catch (...) {
    take(DBARTS_FAILED, "unknown C++ exception");
  }
}

} // namespace bartcore_bridge
