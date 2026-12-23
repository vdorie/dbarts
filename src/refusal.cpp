#include "refusal.hpp"

#include <cstdarg> // va_list
#include <cstdio>  // vsnprintf

namespace bartcore_bridge {

void refuse(dbarts_status status, const char* format, ...) {
  // the size a raise cuts a message at (CapturedError)
  char message[8192];
  std::va_list arguments;
  va_start(arguments, format);
  std::vsnprintf(message, sizeof(message), format, arguments);
  va_end(arguments);
  throw Refusal(status, message);
}

} // namespace bartcore_bridge
