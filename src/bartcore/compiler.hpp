#ifndef BARTCORE_COMPILER_HPP
#define BARTCORE_COMPILER_HPP

/// \file
/// What the engine asks of the compiler beyond the language. gcc and clang take
/// each; anything else gets nothing, which changes no result and costs only
/// time.

/// BARTCORE_PREFETCH hints that an address is about to be read.
///
/// BARTCORE_WARMS_ROWS is 1 where hinting a tree's row numbers in step with a
/// pass over the rows (WarmRows) saves the moves that follow more than it costs
/// the pass, and 0 on x86, where a sweep of many rows takes 4 to 5 percent
/// longer with the hints.
///
/// BARTCORE_ALWAYS_INLINE, before a function or after a lambda's parameters,
/// inlines it whatever the compiler's size estimate says.
///
/// BARTCORE_UNROLL, before a loop over a constant count of 16 at most, unrolls
/// it in full: gcc at -O2 otherwise keeps the loop and, with it, the sums it adds
/// to in memory.
#if defined(__GNUC__) || defined(__clang__)
#  define BARTCORE_PREFETCH(_P_) __builtin_prefetch(_P_)
#  define BARTCORE_ALWAYS_INLINE __attribute__((always_inline))
#else
#  define BARTCORE_PREFETCH(_P_) ((void) 0)
#  define BARTCORE_ALWAYS_INLINE
#endif

#if defined(__x86_64__) || defined(__i386__)
#  define BARTCORE_WARMS_ROWS 0
#else
#  define BARTCORE_WARMS_ROWS 1
#endif

#if defined(__clang__)
#  define BARTCORE_UNROLL _Pragma("clang loop unroll(full)")
#elif defined(__GNUC__)
#  define BARTCORE_UNROLL _Pragma("GCC unroll 16")
#else
#  define BARTCORE_UNROLL
#endif

#endif  // BARTCORE_COMPILER_HPP
