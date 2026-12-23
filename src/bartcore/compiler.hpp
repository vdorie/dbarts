#ifndef BARTCORE_COMPILER_HPP
#define BARTCORE_COMPILER_HPP

/// \file
/// What the engine asks of the compiler beyond the language. gcc and clang take
/// each; anything else gets nothing, which changes no result and costs only
/// time.

/// BARTCORE_PREFETCH hints that an address is about to be read.
///
/// BARTCORE_ALWAYS_INLINE, before a function or after a lambda's parameters,
/// inlines it whatever the compiler's size estimate says.
#if defined(__GNUC__) || defined(__clang__)
#  define BARTCORE_PREFETCH(_P_) __builtin_prefetch(_P_)
#  define BARTCORE_ALWAYS_INLINE __attribute__((always_inline))
#else
#  define BARTCORE_PREFETCH(_P_) ((void) 0)
#  define BARTCORE_ALWAYS_INLINE
#endif

#endif  // BARTCORE_COMPILER_HPP
