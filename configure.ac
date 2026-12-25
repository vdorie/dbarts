#                                               -*- Autoconf -*-
# Process this file with autoconf to produce a configure script.

AC_PREREQ(2.64)
AC_INIT([dbarts],[1.0-0],[vdorie@gmail.com])
AC_CONFIG_SRCDIR([src/R_interface.cpp])
AC_CONFIG_AUX_DIR([tools/build-aux])
AC_CONFIG_HEADERS([src/config.hpp])
AC_CONFIG_HEADERS([src/misc/config.h])
AC_CONFIG_HEADERS([src/external/config.h])
AC_CONFIG_HEADERS([src/include/misc/types.h])

m4_include([tools/m4/ax_check_compile_flag.m4])
m4_include([tools/m4/ax_pthread.m4])
m4_include([tools/m4/ax_compiler_vendor.m4])
m4_include([tools/m4/ax_compiler_ext.m4])

# the type of a predictor code in src/include/misc/types.h, which no code of the
# package reads any more: the engine has its own, xint_t (src/bartcore/data.hpp)
AC_DEFINE_UNQUOTED(XINT_TYPE, uint16_t, [Define to the integer type used to represent feature map.])

# The reference build makes the draws that are compared between processors: it
# spreads a leaf's rows over the same number of sums on every one
# (src/bartcore/rowpass.hpp) and fuses multiply-adds within one expression only
# (below). A weighted row's product is still rounded once where the processor
# fuses it and twice elsewhere, so weighted draws can differ between processors
# in their last digits. The recorded equivalence baselines and the seed-locked
# snapshot tests are keyed to it and run there. Default off. The macro goes on
# the compile line of every source of the package, not into a header, since
# every one that includes the engine has to compile it alike. Windows has no
# configure: src/Makevars.win defines the same macro from an environment
# variable of the same name.
AC_ARG_ENABLE([reference-build],
  [AS_HELP_STRING([--enable-reference-build],
    [add up rows in the same order on every processor, so that draws can be compared between them; a weighted product may still round differently (default: no)])],
  [], [enable_reference_build=no])
AS_IF([test "x$enable_reference_build" != xno],
  [REFERENCE_BUILD_FLAG=-DDBARTS_REFERENCE_BUILD])
AC_SUBST(REFERENCE_BUILD_FLAG)

# Three 0.9-x configure options, removed for 1.0-0 (dec-B107): DESCRIPTION no
# longer claims a BayesTree drop-in, so nothing steers a matching build; the
# second blocked while fits were added or deleted, for package reloading, and
# the engine no longer has that hazard; XINT_TYPE is fixed at uint16_t
# engine-wide (above). Each errors only when the caller passes it explicitly,
# so a build that never touched these flags is unaffected. Stubs for one
# release only; NEWS and TODO track outright removal next release.
AC_ARG_ENABLE([match-bayes-tree],
  [AS_HELP_STRING([--enable-match-bayes-tree],
    [removed for 1.0-0; dbarts no longer builds a BayesTree-matching stream])],
  [AC_MSG_ERROR([--enable-match-bayes-tree was removed for 1.0-0 along with the BayesTree drop-in claim; there is no replacement, and this stub itself is deleted in the next release])])
AC_ARG_ENABLE([thread-safe-unload],
  [AS_HELP_STRING([--enable-thread-safe-unload],
    [removed for 1.0-0; the engine no longer needs it])],
  [AC_MSG_ERROR([--enable-thread-safe-unload was removed for 1.0-0; it blocked while fits were added or deleted, for package reloading, which the engine no longer needs, so there is no replacement, and this stub itself is deleted in the next release])])
AC_ARG_WITH([xint-size],
  [AS_HELP_STRING([--with-xint-size],
    [removed for 1.0-0; XINT_TYPE is fixed at uint16_t engine-wide])],
  [AC_MSG_ERROR([--with-xint-size was removed for 1.0-0; XINT_TYPE is fixed at uint16_t engine-wide with no build-time override, and this stub itself is deleted in the next release])])

# Checks for programs.
: ${R_HOME=`R RHOME`}
if test -z "${R_HOME}"; then
  echo "could not determine R_HOME"
  exit 1
fi
CC=`"${R_HOME}/bin/R" CMD config CC`
CFLAGS=`"${R_HOME}/bin/R" CMD config CFLAGS`
CPICFLAGS=`"${R_HOME}/bin/R" CMD config CPICFLAGS`
CPPFLAGS=`"${R_HOME}/bin/R" CMD config CPPFLAGS`

# src/Makevars.in sets CXX_STD = CXX20, so the C++ probes below have to run
# against the C++20 toolchain rather than the compiler's default standard
CXX20=`"${R_HOME}/bin/R" CMD config CXX20`
if test -z "${CXX20}"; then
  AC_MSG_ERROR([no C++20 compiler is available; dbarts requires C++20])
fi
CXX20STD=`"${R_HOME}/bin/R" CMD config CXX20STD`
CXX="${CXX20} ${CXX20STD}"
CXXFLAGS=`"${R_HOME}/bin/R" CMD config CXX20FLAGS`
CXXPICFLAGS=`"${R_HOME}/bin/R" CMD config CXX20PICFLAGS`

AC_PROG_CC
AC_PROG_CPP
AC_PROG_CXX
AC_PROG_CXXCPP

AC_LANG(C)
AC_LANG_PUSH(C++)
AC_C_RESTRICT
AC_LANG_POP(C++)

AC_CANONICAL_HOST
AX_COMPILER_VENDOR
AC_SUBST(COMPILER_VENDOR, $ax_cv_c_compiler_vendor)
AX_COMPILER_EXT

# The reference build fuses multiply-adds within one expression only, clang's
# default and the rule the engine's arithmetic is written for; GCC's default
# fuses across statements and decides per copy of an inline function, so two
# code paths sharing arithmetic can round differently. Shipped builds keep the
# compiler's default. buildInfo() reports the rule as "on" for every reference
# build, so a compiler that rejects the flag cannot build one.
AS_IF([test "x$enable_reference_build" != xno], [
  AX_CHECK_COMPILE_FLAG([-ffp-contract=on], [FP_CONTRACT_CFLAG=-ffp-contract=on],
    [AC_MSG_ERROR([--enable-reference-build needs a C compiler that accepts -ffp-contract=on])])
  AC_LANG_PUSH(C++)
  AX_CHECK_COMPILE_FLAG([-ffp-contract=on], [FP_CONTRACT_CXXFLAG=-ffp-contract=on],
    [AC_MSG_ERROR([--enable-reference-build needs a C++ compiler that accepts -ffp-contract=on])])
  AC_LANG_POP(C++)
])
AC_SUBST(FP_CONTRACT_CFLAG)
AC_SUBST(FP_CONTRACT_CXXFLAG)

# Checks for libraries.
AX_PTHREAD
AC_SUBST(PTHREAD_CFLAGS)
AC_SUBST(PTHREAD_LIBS)

# Checks for header files.
AC_CHECK_HEADERS([unistd.h])

# Checks for library functions.
AC_CHECK_FUNCS([gettimeofday])
AC_CHECK_FUNCS([clock_gettime])
AC_CHECK_FUNCS([ffs])
AC_FUNC_ALLOCA

AC_LANG_PUSH(C++)
AC_FUNC_STRERROR_R
AC_LANG_POP

AC_CONFIG_FILES([src/Makevars])
AC_OUTPUT
