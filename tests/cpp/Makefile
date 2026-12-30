# Requires an in-place package build first (R CMD INSTALL . leaves src/*.a).

CXX ?= c++
# Compile through ccache where it is installed (CCACHE= turns it off). A compiler
# that names ccache already, or a CXX on make's command line, is used as given.
# Objects are shared between directories, so with -g a reused one names the
# directory it was first compiled in. /usr/bin/c++ on macOS is a launcher that an
# upgrade need not touch, so the compiler's version is asked for, not its mtime.
CCACHE ?= $(shell command -v ccache 2>/dev/null)
cached = $(if $(findstring ccache,$(1)),$(1),$(strip $(CCACHE) $(1)))
CXX := $(call cached,$(CXX))
export CCACHE_NOHASHDIR := 1
export CCACHE_COMPILERCHECK := %compiler% --version
# Direct mode misses a new header earlier on the include path: an old object.
export CCACHE_NODIRECT := 1
# No -g, which adds about 30% to the compile. A sanitizer, valgrind or
# debugger build needs it for line numbers: OPT="-O2 -g -fsanitize=address"
OPT ?= -O2
# external/io.h (ext_printf) pulls in R's print headers
R_CPPFLAGS := $(shell R CMD config --cppflags)
# -I../../inst/include: the shipped header, which the bridge's shared
# internals include for the flat C API's per-draw struct
CPPFLAGS += -I../../src/include -I../../src -I../../inst/include $(R_CPPFLAGS)
# Scaffolding builds append their own defines here rather than through
# CPPFLAGS, which a command-line assignment would replace wholesale:
#   make EXTRA_CPPFLAGS=-DBARTCORE_MOVE_CENSUS
CPPFLAGS += $(EXTRA_CPPFLAGS)
# The warm start's install fault (chain.hpp's TestInstallFault): every build
# here has it, so the alloc suite always reaches the restore after a failed
# rebuild; the package build never defines it.
CPPFLAGS += -DBARTCORE_TEST_INSTALL_FAULT
# -Werror=switch is a gate, not a style: the engine's switches over
# ResponseKind carry no default arm, so a new kind that is not
# classified at every one of them must break this build rather than
# inherit gaussian's behavior. The package build only warns (CRAN
# forbids -Werror there), which is why the hard failure lives here.
CXXFLAGS += -std=gnu++20 -Wall -Wextra -Werror=switch \
            -Werror=return-type -MMD -MP
# Multiply-adds fuse within one expression only, clang's default and the rule
# the engine's arithmetic is written for. GCC's default fuses across statements
# and decides per copy, so on a target with FMA two copies of one inline
# function (two instantiations, or an inlined and an out-of-line one, which the
# linker may take from any object) round differently, and the suites that
# compare code paths bitwise fail with the arithmetic intact.
CXXFLAGS += -ffp-contract=on
# What build-flags records, as make reads it back when test_bartcore starts one
# (BUILT). Exported, so the shell never parses a quote in it, and := so a
# suite's own additions below stay out of it. The path is there for a built
# tree that is copied: the copies are dated now, not when they were made.
TREE := $(abspath ../..)
hash := \#
define newline


endef
recorded = $(1) := $(subst $(hash),\$(hash),$(subst $$,$$$$,$($(1))))$(newline)
export BUILD_FLAGS := $(foreach v,TREE CXX OPT CXXFLAGS CPPFLAGS,$(call recorded,$(v)))
ifdef BUILT
  include build-flags
  ifneq ($(TREE),$(abspath ../..))
    $(error this tree was copied after its last make; run make)
  endif
endif
# The second $(1) seconds ago, as touch -t takes it: BSD's date, then GNU's
ago = $$(at=$$(($$(date +%s) - $(1))); f=+%Y%m%d%H%M.%S; \
        date -u -r $$at $$f 2>/dev/null || date -u -d @$$at $$f)

LIBS := ../../src/misc.a ../../src/external.a ../../src/rc.a
# external.a's rng object references the R API even for non-native
# algorithms; satisfy it with libR (never called at runtime here).
R_LDFLAGS := $(shell R CMD config --ldflags)

# One translation unit per suite plus the shared assert/fixture helpers and
# main()'s registration; -MMD -MP below tracks each one's engine-header
# dependencies so only the affected objects rebuild on a header touch.
# engine.cpp holds the samplers they all link to (engine.hpp).
SOURCES := main.cpp assert.cpp common.cpp engine.cpp test_data.cpp test_tree.cpp \
           test_scan.cpp test_grow.cpp test_dart.cpp test_moves.cpp test_interaction.cpp \
           test_model.cpp test_sampler.cpp test_shape.cpp \
           test_state.cpp test_capi.cpp test_capabilities.cpp \
           test_ensemble.cpp test_monotone.cpp test_level_shift.cpp \
           test_alloc.cpp test_fuzz.cpp \
           test_nmath.cpp test_frequency.cpp test_pgdensity.cpp test_pgdraw.cpp test_pgstep.cpp \
           test_pgfreed.cpp test_pgrows.cpp test_pgunit.cpp test_exponential.cpp \
           test_normal.cpp test_gammarows.cpp test_gammablock.cpp \
           test_sweep_check.cpp test_marks.cpp test_rowpass.cpp test_treefits.cpp \
           test_leafmap.cpp \
           test_rowtest.cpp test_bridge_core.cpp test_fit_draws.cpp \
           test_response_facts.cpp test_byte_scan.cpp test_tree_rows.cpp
OBJECTS := $(SOURCES:.cpp=.o)
DEPS := $(SOURCES:.cpp=.d) absent.d

# The cell test reads counts the engine takes only under BARTCORE_PATH_COUNTERS,
# which every object of its program is compiled with: one without would give the
# linker a second, silent copy of the same functions.
COUNTED := assert.counted.o common.counted.o engine.counted.o test_cells.counted.o
DEPS += $(COUNTED:.o=.d)

# The half of the bridge with no R in it, built here with the suites' own
# options so its suite can link it; bridge-core-standalone below compiles the
# same sources where no R header can be found.
BRIDGE_CORE := bridge_core refusal captured_error sampler_build C_interface
OBJECTS += $(BRIDGE_CORE:=.o) host_standalone.o
DEPS += $(BRIDGE_CORE:=.d) host_standalone.d

# The shipped header must compile without a warning in every standard a consumer
# may ask for: its prototype view with NO R include path (a consumer that
# includes it before any R header, and a program with no R in it), and its stub
# view with R's headers as the system's, so the only warnings are its own.
# Nothing is linked.
HEADER := ../../inst/include/dbarts/dbarts.h
HEADER_WARNINGS := -pedantic -Wall -Wextra -Werror -Wno-unused-function -c -o /dev/null
HEADER_STUBS := -DDBARTS_USE_STUBS $(patsubst -I%,-isystem%,$(R_CPPFLAGS))
CC ?= cc

# --- The standalone build (DBARTS_HOST_STANDALONE): no R header, no libR ---
#
# The recipe a binding for another language copies: the support libraries and
# the copy of R's math (standalone/nmath), configured by the checked-in headers
# in standalone/config since configure reads R CMD config, compiled into
# build-standalone/ and never into src/, where a later R CMD INSTALL would link
# a stray object into dbarts.so. The C compiler and flags default to R's own:
# only those make the copy R's code bit for bit (contraction of a * b + c, for
# one) and the kernels the R build's; a build without R sets RCC and RCFLAGS.
RCC ?= $(or $(shell R CMD config CC 2>/dev/null),cc)
RCC := $(call cached,$(RCC))
RCFLAGS ?= $(shell R CMD config CFLAGS 2>/dev/null)
AR ?= ar

STANDALONE := ../../standalone
SA_BUILD := build-standalone
# A source's own "config.h" resolves next to the source first, so in a tree
# configure has run in, misc and external read configure's copy of the same
# values
SA_CPPFLAGS := -DDBARTS_HOST_STANDALONE -DNDEBUG -I$(STANDALONE)/config -I../../src/include

NMATH_DIR := $(STANDALONE)/nmath
NMATH_SOURCES := $(wildcard $(NMATH_DIR)/*.c)
NMATH_OBJECTS := $(patsubst $(NMATH_DIR)/%.c,$(SA_BUILD)/nmath/%.o,$(NMATH_SOURCES))
NMATH_LIB := $(SA_BUILD)/nmath/libnmath.a
NMATH_CPPFLAGS := -DMATHLIB_STANDALONE -include errno.h -include $(NMATH_DIR)/prefix.h \
                  -I$(NMATH_DIR)/include

all: header-compiles bridge-core-standalone test_bartcore r-math-symbols signgam-free standalone-config standalone-math \
     standalone-consumer spec-append

# -Wno-unused-function: the header's static inline helper
# (dbarts_dense_predictor_source) and its stubs have no caller when the header
# is compiled alone. A stub whose status is ignored must warn, all but
# dbarts_sampler_destroy's: ignored_status.c gives no warning as it stands, and
# when it ignores every entry's result, one for each of the others. Each is
# compiled through to code: gcc says nothing of an ignored status in C before
# that.
MARKED_ENTRIES = $(shell grep 'dbarts_status, dbarts_sampler_' $(HEADER) | \
                   grep -v -c dbarts_sampler_destroy)
header-compiles:
	@set -e; for view in "" "$(HEADER_STUBS)"; do \
	  for std in c99 c11 c17 c2x; do \
	    $(CC) -std=$$std $(HEADER_WARNINGS) $$view -x c $(HEADER); \
	  done; \
	  for std in c++11 c++14 c++17 c++20 c++2b; do \
	    $(CXX) -std=$$std $(HEADER_WARNINGS) $$view -x c++ $(HEADER); \
	  done; \
	done
	@ignores() { $$1 $(HEADER_WARNINGS) $$2 -I../../inst/include \
	    $(patsubst -I%,-isystem%,$(R_CPPFLAGS)) ignored_status.c; }; \
	set -e; export LC_ALL=C; for how in "$(CC) -std=c99 -x c" "$(CC) -std=c2x -x c" \
	    "$(CXX) -std=c++11 -x c++" "$(CXX) -std=c++17 -x c++"; do \
	  ignores "$$how"; \
	  warned=$$(ignores "$$how" "-DIGNORE_EVERY_RESULT -Wno-error" 2>&1 | \
	    grep -c 'warning: ignoring return value') || :; \
	  if [ "$$warned" != $(MARKED_ENTRIES) ]; then \
	    echo "error: $$how warns of $$warned ignored statuses, not $(MARKED_ENTRIES)" >&2; \
	    exit 1; \
	  fi; \
	done
	@echo "header-compiles: no warning, but one for each of $(MARKED_ENTRIES) ignored statuses"

# The tests compile when they are run, since only then is it known which suites
# are wanted: launcher.sh has this Makefile, with the flags recorded here, build
# suite-all or the program of one suite. Moved into place, so that a launcher
# already running keeps the file it is reading.
test_bartcore: launcher.sh build-flags $(NMATH_LIB)
	cp launcher.sh $@.new && mv -f $@.new $@

# The shared half of the bridge and the flat C API's entries name nothing of
# R's: they compile with no R include path, as a build without R compiles them.
# Adding $(R_CPPFLAGS) here would defeat the target.
bridge-core-standalone:
	$(CXX) -std=gnu++20 -Wall -Wextra -Werror=switch $(SA_CPPFLAGS) -I../../src \
	  -I../../inst/include -fsyntax-only \
	  $(STANDALONE)/host_standalone.cpp $(BRIDGE_CORE:%=../../src/%.cpp)
	@echo "bridge-core-standalone: no R header in $(BRIDGE_CORE)"

# What the bridge prints and warns of goes to standard output in the suites, as
# in the standalone build: external.a's own would call into an R that never
# started, and an object named ahead of the archive is the one linked.
SUITE_IO := $(SA_BUILD)/external/io_standalone.o

# The copy of R's math rides along so the nmath suite can compare it with
# libR's on its grid; its prefix keeps the two apart. It follows external.a,
# whose pnorm it calls and which random.o always pulls in.
define link
$(CXX) $(OPT) $(CXXFLAGS) $(CPPFLAGS) -o $@ $^ $(R_LDFLAGS) -lpthread -lm
@# an object compiled next is dated a second back, and must still be newer
@# than this program
@sleep 2
endef
suite-all: $(OBJECTS) $(SUITE_IO) $(LIBS) $(NMATH_LIB)
	$(link)
# engine.cpp is the dearest file to compile, so a suite whose file never says
# Sampler does without it; were one to need it all the same, it would not link.
# The bridge's half likewise goes to the suites that include its header.
BRIDGE_OBJECTS := $(BRIDGE_CORE:=.o) host_standalone.o $(SUITE_IO)
.SECONDEXPANSION:
suite-%: main.o assert.o common.o absent.o test_%.o \
         $$(if $$(shell grep -l Sampler test_$$*.cpp),engine.o) \
         $$(if $$(shell grep -l bridge_core.hpp test_$$*.cpp),$(BRIDGE_OBJECTS)) \
         $(LIBS) $(NMATH_LIB)
	$(link)

suite-cells: $(COUNTED) $(LIBS)
	$(link)
# NDEBUG, as in the package: an assert that checks a quick way takes the slow one
%.counted.o: CPPFLAGS += -DBARTCORE_PATH_COUNTERS -DNDEBUG
# The counts are the same at any level, and at this one the engine compiles in a
# quarter of the time
%.counted.o: OPT := -O0

# main() calls every suite, so a program of one needs the others defined: here
# each is a failure, taken from common.hpp's declarations, and weak, so that the
# suite linked beside it is the one that runs.
absent.cpp: common.hpp
	@{ echo '#include "common.hpp"'; sed -n -E \
	  's/^void (run[A-Za-z]*Tests)(\(.*\));$$/__attribute__((weak)) void \1\2 { check(false, "\1 is not in this program"); }/p' \
	  $<; } > $@
absent.o: CXXFLAGS += -Wno-unused-parameter

# The evaluator's suite is built with products contracted across statements
# (GCC's default in GNU modes where the target has a fused multiply-add), so
# its double-double gate fails if the error-free transformations lose their
# barrier.
test_pgdensity.o: CXXFLAGS += -ffp-contract=fast

# The marks' inventory reads the bridge's registration table from the source
# tree.
test_marks.o: CPPFLAGS += -DDBARTS_SOURCE_ROOT='"$(abspath ../..)"'

# An object is dated the second before its compile starts, so an edit made any
# time after that is newer than it, even after a parallel build that failed and
# even to macOS's make, which compares whole seconds.
define compile
before=$(call ago,1); $(CXX) $(OPT) $(CXXFLAGS) $(CPPFLAGS) -c -o $@ $< && \
  TZ=UTC0 touch -t $$before $@
endef
%.o: %.cpp
	$(compile)
%.counted.o: %.cpp
	$(compile)
$(BRIDGE_CORE:=.o): %.o: ../../src/%.cpp
	$(compile)
# The suites run no R, so what the bridge asks of the program around it is the
# standalone build's answer.
host_standalone.o: ../../standalone/host_standalone.cpp
	$(compile)
# The one bridge source that creates samplers takes the instantiations of
# engine.o, as the suites do, rather than compiling its own.
sampler_build.o: CPPFLAGS += -include engine.hpp

# Every object depends on the compiler and flags it was built with, so a
# sanitizer build after a plain one recompiles, and on the tree they were built
# in. The file changes only when these do, and under launcher.sh's lock, since an
# object still compiling with the old flags would come out newer than the new
# ones. The first pause makes it newer than everything there already, the second
# no newer than the objects that follow.
$(OBJECTS) $(COUNTED) absent.o: build-flags
ifndef BUILT
build-flags: FORCE
	@printf '%s\n' "$$BUILD_FLAGS" | cmp -s - $@ 2>/dev/null || { exec 9< launcher.sh; \
	  perl lock.pl <&9 && sleep 1 && \
	  printf '%s\n' "$$BUILD_FLAGS" > $@ && TZ=UTC0 touch -t $(call ago,0) $@ && sleep 1; }
endif

-include $(DEPS)

$(SA_BUILD)/nmath $(SA_BUILD)/misc $(SA_BUILD)/external:
	mkdir -p $@

$(SA_BUILD)/nmath/%.o: $(NMATH_DIR)/%.c $(NMATH_DIR)/prefix.h $(NMATH_DIR)/nmath.h \
                       $(NMATH_DIR)/dpq.h | $(SA_BUILD)/nmath
	$(RCC) $(RCFLAGS) $(NMATH_CPPFLAGS) -c -o $@ $<

# Every symbol the copy defines must carry the prefix, or a program that also
# links R or libRmath would see two definitions; a sanitizer's bookkeeping
# symbols are the compiler's, not the copy's.
$(NMATH_LIB): $(NMATH_OBJECTS)
	@unprefixed=$$(nm -g $(NMATH_OBJECTS) | awk 'NF == 3 && $$2 != "U" { print $$3 }' | \
	  grep -v -E '^_?dbarts_nmath_' | grep -v -E '^_*(asan|ubsan|sanitizer)_'); \
	if [ -n "$$unprefixed" ]; then \
	  echo "error: the copy of R's math defines unprefixed symbols:" $$unprefixed >&2; exit 1; \
	fi
	$(AR) -crs $@ $(NMATH_OBJECTS)

# misc through its own Makefile, read from here with vpath at src/misc, and
# the per-file instruction-set flags configure passes on this architecture
SA_ARCH := $(shell uname -m)
ifeq ($(SA_ARCH),x86_64)
  SA_SIMD_FLAGS := AVX_FLAG=-mavx AVX2_FLAG=-mavx2
endif
ifneq (,$(filter arm64 aarch64,$(SA_ARCH)))
  SA_SIMD_FLAGS := NEON_FLAG="-mfloat-abi=softfp -mfpu=neon"
endif
SA_MISC_LIB := $(SA_BUILD)/misc/libmisc.a

$(SA_MISC_LIB): FORCE | $(SA_BUILD)/misc
	$(MAKE) -C $(SA_BUILD)/misc -f $(abspath ../../src/misc/Makefile) \
	  -f $(CURDIR)/standalone-misc.mk library \
	  MISC_SRC=$(abspath ../../src/misc) INCLUDE_DIR=$(abspath ../../src/include) \
	  SA_CONFIG=$(abspath $(STANDALONE)/config) \
	  MISC_LIB=libmisc.a CC="$(RCC)" ALL_CFLAGS="$(RCFLAGS)" AR="$(AR)" ARFLAGS=-crs \
	  ALL_CPPFLAGS="-DNDEBUG -I$(abspath $(STANDALONE)/config/misc) \
	    -I$(abspath $(STANDALONE)/config) -I$(abspath ../../src/include)" \
	  $(SA_SIMD_FLAGS)

# external without its R-only parts: io_standalone.c in place of io.c
SA_EXTERNAL_SOURCES := ../../src/external/pnorm.c ../../src/external/randomBase.c \
                       ../../src/external/randomNorm.c ../../src/external/random.c \
                       $(STANDALONE)/io_standalone.c
SA_EXTERNAL_OBJECTS := $(addprefix $(SA_BUILD)/external/,$(notdir $(SA_EXTERNAL_SOURCES:.c=.o)))
SA_EXTERNAL_LIB := $(SA_BUILD)/external/libexternal.a
SA_EXTERNAL_CPPFLAGS := $(SA_CPPFLAGS) -I$(STANDALONE)/config/external

$(SA_BUILD)/external/%.o: ../../src/external/%.c | $(SA_BUILD)/external
	$(RCC) $(RCFLAGS) $(SA_EXTERNAL_CPPFLAGS) -MMD -MP -c -o $@ $<

$(SA_BUILD)/external/%.o: $(STANDALONE)/%.c | $(SA_BUILD)/external
	$(RCC) $(RCFLAGS) $(SA_EXTERNAL_CPPFLAGS) -MMD -MP -c -o $@ $<

$(SA_EXTERNAL_LIB): $(SA_EXTERNAL_OBJECTS)
	$(AR) -crs $@ $(SA_EXTERNAL_OBJECTS)

-include $(SA_EXTERNAL_OBJECTS:.o=.d) $(SA_BUILD)/standalone_math.d

# compiled and linked in two steps, so no .dSYM directory is left on macOS
$(SA_BUILD)/standalone_math.o: standalone_math.c | $(SA_BUILD)/external
	$(RCC) $(RCFLAGS) $(SA_CPPFLAGS) -MMD -MP -c -o $@ $<

$(SA_BUILD)/standalone_math: $(SA_BUILD)/standalone_math.o $(SA_EXTERNAL_LIB) $(SA_MISC_LIB) \
                             $(NMATH_LIB)
	$(RCC) $(RCFLAGS) -o $@ $(SA_BUILD)/standalone_math.o $(SA_EXTERNAL_LIB) $(SA_MISC_LIB) \
	  $(NMATH_LIB) -lpthread -lm
	@# macOS's make compares whole seconds: without this an edit made straight
	@# after a build is not rebuilt
	@sleep 1

# Fails unless the one pnorm $(1) defines or imports, by the name pnorm5 under
# any prefix, is the package's own. An imported pnorm_both is R's, the routine
# its pnorm5 calls; the package's own is private to its file. A compiler's
# suffix on a split function (.cold) is dropped.
define one-pnorm
@names=$$(nm $(1) | awk '{ sub(/^_/, "", $$NF); sub(/[.].*$$/, "", $$NF); \
  imported = $$(NF - 1) == "U"; \
  if ($$NF ~ /(^|_)pnorm5$$/ || (imported && $$NF ~ /(^|_)pnorm_both$$/)) \
    print (imported ? "undefined " : "") $$NF }' | sort -u); \
if [ "$$names" != dbarts_pnorm5 ]; then \
  echo "error: $(1)'s pnorm is not dbarts_pnorm5 alone:" $$names >&2; exit 1; \
fi
endef

# Fails where a program references a symbol of R's.
define refuse-r-symbols
@rsyms=$$(nm -u $(1) | grep -E '^ *U? *_?(Rf_|R_|Rprintf|REprintf|unif_rand|norm_rand)'); \
if [ -n "$$rsyms" ]; then \
  echo "error: $(1) references R:" $$rsyms >&2; exit 1; \
fi; \
echo "$@: no R symbol in $(1)"
endef

# Builds, runs, and checks the binary references nothing of R and holds one
# pnorm.
standalone-math: $(SA_BUILD)/standalone_math
	./$(SA_BUILD)/standalone_math
	$(call refuse-r-symbols,$(SA_BUILD)/standalone_math)
	$(call one-pnorm,$(SA_BUILD)/standalone_math)

# --- The library without R, as a C program uses it ---
#
# The bridge's half with no R in it, the engine's instantiations and the
# support libraries, twice: from the tree's files into shipped/, and into
# appended/ from the copies append_spec.awk grows as a later release would.
# standalone_consumer.c is linked with the first; compiled again against the
# grown header and compiled as it was, it is linked with the second, and all
# three print the same draws.
SA_LIBRARY := $(BRIDGE_CORE) host_standalone
SA_SHIPPED := $(SA_BUILD)/shipped
SA_APPENDED := $(SA_BUILD)/appended
SA_SHIPPED_LIBRARY := $(SA_LIBRARY:%=$(SA_SHIPPED)/%.o)
SA_APPENDED_LIBRARY := $(SA_LIBRARY:%=$(SA_APPENDED)/%.o)
SA_SUPPORT := $(SA_BUILD)/engine.o $(SA_EXTERNAL_LIB) $(SA_MISC_LIB) $(NMATH_LIB)
SA_GROWN := $(SA_APPENDED)/dbarts/dbarts.h $(SA_APPENDED)/C_interface.cpp \
            $(SA_APPENDED)/bridge_core.cpp

# sampler_build.cpp takes its instantiations from engine.o, as the suites' does
SA_COMPILE = $(CXX) $(OPT) $(CXXFLAGS) $(SA_CPPFLAGS) $(1) -I../../src -I. -c -o $@ $<
SA_SHIPPED_FLAGS := -I../../inst/include
# the grown structs' initializers end before the fields added to them
SA_APPENDED_FLAGS := -I$(SA_APPENDED) -Wno-missing-field-initializers
$(SA_SHIPPED)/sampler_build.o $(SA_APPENDED)/sampler_build.o: \
  CXXFLAGS += -include engine.hpp

$(SA_SHIPPED) $(SA_APPENDED)/dbarts:
	mkdir -p $@

$(SA_BUILD)/engine.o: engine.cpp | $(SA_SHIPPED)
	$(call SA_COMPILE,$(SA_SHIPPED_FLAGS))
$(SA_SHIPPED)/%.o: ../../src/%.cpp | $(SA_SHIPPED)
	$(call SA_COMPILE,$(SA_SHIPPED_FLAGS))
$(SA_SHIPPED)/%.o: $(STANDALONE)/%.cpp | $(SA_SHIPPED)
	$(call SA_COMPILE,$(SA_SHIPPED_FLAGS))

$(SA_APPENDED)/dbarts/dbarts.h: $(HEADER) append_spec.awk | $(SA_APPENDED)/dbarts
	awk -f append_spec.awk $< > $@.new && mv -f $@.new $@
$(SA_APPENDED)/C_interface.cpp $(SA_APPENDED)/bridge_core.cpp: \
  $(SA_APPENDED)/%.cpp: ../../src/%.cpp append_spec.awk | $(SA_APPENDED)/dbarts
	awk -f append_spec.awk $< > $@.new && mv -f $@.new $@
$(SA_APPENDED)/C_interface.o $(SA_APPENDED)/bridge_core.o: \
  $(SA_APPENDED)/%.o: $(SA_APPENDED)/%.cpp $(SA_GROWN)
	$(call SA_COMPILE,$(SA_APPENDED_FLAGS))
$(SA_APPENDED)/%.o: ../../src/%.cpp $(SA_GROWN)
	$(call SA_COMPILE,$(SA_APPENDED_FLAGS))
$(SA_APPENDED)/%.o: $(STANDALONE)/%.cpp $(SA_GROWN)
	$(call SA_COMPILE,$(SA_APPENDED_FLAGS))

# as the suites' objects do, each depends on the flags it was built with
$(SA_BUILD)/engine.o $(SA_SHIPPED_LIBRARY) $(SA_APPENDED_LIBRARY): build-flags

# the consumers are C99, and read dbarts.h alone
SA_CONSUMER_CC = $(CC) -std=c99 -pedantic -Wall -Wextra -MMD -MP -c -o $@ $<
$(SA_SHIPPED)/standalone_consumer.o $(SA_SHIPPED)/spec_append_released.o: \
  $(SA_SHIPPED)/%.o: %.c | $(SA_SHIPPED)
	$(SA_CONSUMER_CC) $(SA_SHIPPED_FLAGS)
$(SA_APPENDED)/standalone_consumer.o $(SA_APPENDED)/spec_append.o: \
  $(SA_APPENDED)/%.o: %.c $(SA_GROWN)
	$(SA_CONSUMER_CC) $(SA_APPENDED_FLAGS)

SA_LINK = $(CXX) $(OPT) $(CXXFLAGS) -o $@ $^ -lpthread -lm
$(SA_SHIPPED)/standalone_consumer: $(SA_SHIPPED)/standalone_consumer.o \
                                   $(SA_SHIPPED_LIBRARY) $(SA_SUPPORT)
	$(SA_LINK)
$(SA_SHIPPED)/spec_append: $(SA_APPENDED)/spec_append.o $(SA_SHIPPED)/spec_append_released.o \
                           $(SA_SHIPPED_LIBRARY) $(SA_SUPPORT)
	$(SA_LINK)
$(SA_APPENDED)/released_consumer: $(SA_SHIPPED)/standalone_consumer.o \
                                  $(SA_APPENDED_LIBRARY) $(SA_SUPPORT)
	$(SA_LINK)
$(SA_APPENDED)/standalone_consumer: $(SA_APPENDED)/standalone_consumer.o \
                                    $(SA_APPENDED_LIBRARY) $(SA_SUPPORT)
	$(SA_LINK)
$(SA_APPENDED)/spec_append: $(SA_APPENDED)/spec_append.o $(SA_SHIPPED)/spec_append_released.o \
                            $(SA_APPENDED_LIBRARY) $(SA_SUPPORT)
	$(SA_LINK)

-include $(SA_BUILD)/engine.d $(SA_SHIPPED_LIBRARY:.o=.d) $(SA_APPENDED_LIBRARY:.o=.d) \
         $(SA_SHIPPED)/standalone_consumer.d $(SA_SHIPPED)/spec_append_released.d \
         $(SA_APPENDED)/standalone_consumer.d $(SA_APPENDED)/spec_append.d

standalone-consumer: $(SA_SHIPPED)/standalone_consumer
	./$< > $(SA_SHIPPED)/consumer.txt
	$(call refuse-r-symbols,$<)
	$(call one-pnorm,$<)

spec-append: standalone-consumer $(SA_SHIPPED)/spec_append $(SA_APPENDED)/released_consumer \
             $(SA_APPENDED)/standalone_consumer $(SA_APPENDED)/spec_append
	./$(SA_APPENDED)/released_consumer | cmp - $(SA_SHIPPED)/consumer.txt
	./$(SA_APPENDED)/standalone_consumer | cmp - $(SA_SHIPPED)/consumer.txt
	./$(SA_APPENDED)/spec_append > $(SA_APPENDED)/appended.txt
	./$(SA_SHIPPED)/spec_append refused
	@echo "$@: older and newer descriptions make the same samplers, and what a library lacks is refused"

# Not part of all: it wants the dbarts this tree built where R finds it.
standalone-draws: spec-append
	Rscript standalone_draws.R $(SA_SHIPPED)/consumer.txt $(SA_APPENDED)/appended.txt

# The R package's dbarts.so (left in src/ by the in-place build) calls the
# package's pnorm, never R's, and for the other five names the engine and the
# support library use, R's own math, never the copy: no dbarts_nmath_ symbol is
# in the library. Draws cannot tell the routines apart where they agree, so
# this reads the symbols.
R_MATH_NAMES := Rf_qnorm5 Rf_dnorm4 Rf_qt Rf_qchisq Rf_lchoose
r-math-symbols:
	@so=../../src/dbarts.so; \
	if [ ! -f $$so ]; then echo "error: $$so not found; run 'R CMD INSTALL .' first" >&2; exit 1; fi; \
	undefined=$$(nm -u $$so); \
	for name in $(R_MATH_NAMES); do \
	  echo "$$undefined" | grep -q -E "^ *U? *_?$$name\$$" || \
	    { echo "error: $$so does not call R's $$name" >&2; exit 1; }; \
	done; \
	if nm $$so | grep -q dbarts_nmath_; then \
	  echo "error: $$so carries the standalone copy of R's math" >&2; exit 1; \
	fi
	$(call one-pnorm,../../src/dbarts.so)
	@echo "r-math-symbols: ../../src/dbarts.so calls its own pnorm and R's $(R_MATH_NAMES)"

# The package's dbarts.so calls no log-gamma that writes the process-wide
# signgam, which chains on worker threads would race on, and reads no signgam
# itself: every log-gamma goes through misc_logGamma, the reentrant form. A
# ThreadSanitizer run sees the race only on a path its suites reach; this reads
# the symbols, which glibc versions (lgamma@GLIBC_2.23) and also exports under
# its _FloatN names. It cannot see inside libR: the model suite's signgam probe
# covers the R routines a chain calls.
SIGNGAM_NAMES := lgamma lgammaf lgammal gamma gammaf gammal signgam __signgam \
                 lgammaf32 lgammaf64 lgammaf128 lgammaf32x lgammaf64x
signgam-free:
	@so=../../src/dbarts.so; \
	if [ ! -f $$so ]; then echo "error: $$so not found; run 'R CMD INSTALL .' first" >&2; exit 1; fi; \
	undefined=$$(nm -u $$so); \
	for name in $(SIGNGAM_NAMES); do \
	  if echo "$$undefined" | grep -q -E "^ *U? *_?$$name(@.*)?\$$"; then \
	    echo "error: $$so calls $$name, which writes signgam; use misc_logGamma" >&2; exit 1; \
	  fi; \
	done; \
	echo "signgam-free: $$so calls none of $(SIGNGAM_NAMES)"

# The checked-in configuration headers define what configure's define, value
# for value. In a tree configure has run in, a misc or external source reads
# configure's config.h, not the checked-in one, so no build here would notice
# one drifting; this compares what each pair defines, with this compiler and
# architecture, and names every macro that differs.
SA_CONFIG_PAIRS := misc/config.h:../../src/misc/config.h \
                   external/config.h:../../src/external/config.h
standalone-config:
	@status=0; \
	for pair in $(SA_CONFIG_PAIRS); do \
	  ours=$(STANDALONE)/config/$${pair%%:*}; generated=$${pair#*:}; \
	  if [ ! -f $$generated ]; then \
	    echo "error: $$generated not found; run 'R CMD INSTALL .' first" >&2; exit 1; \
	  fi; \
	  a=$$($(RCC) $(RCFLAGS) -dM -E -x c $$ours); \
	  b=$$($(RCC) $(RCFLAGS) -dM -E -x c $$generated); \
	  if [ -z "$$a" ] || [ -z "$$b" ]; then \
	    echo "error: the preprocessor gave no macros for $$ours or $$generated" >&2; exit 1; \
	  fi; \
	  differ=$$(printf '%s\n%s\n' "$$a" "$$b" | sort | uniq -u | awk '{ print $$2 }' | sort -u); \
	  if [ -n "$$differ" ]; then \
	    echo "error: $$ours and $$generated differ in:" $$differ >&2; status=1; \
	  fi; \
	done; \
	if [ $$status -ne 0 ]; then exit 1; fi; \
	echo "standalone-config: standalone/config defines configure's values"

FORCE:

run: test_bartcore
	MAKEFLAGS= ./test_bartcore

# A failed compile must stop test_bartcore, never leave it to run the program
# built before. Here every file counts as edited (-B) and the compiler is one
# that fails, at the first object, so nothing built changes.
launcher-check: test_bartcore
	MAKEFLAGS= ./test_bartcore nmath
	MAKEFLAGS="-B CXX=false" ./test_bartcore nmath; test $$? -eq 2

# Every path is spelled out: no deletion here reads a variable or a glob.
clean:
	rm -f test_bartcore test_bartcore.new build-flags absent.cpp absent.o absent.d
	rm -f suite-all suite-data suite-tree suite-scan suite-grow suite-moves
	rm -f suite-interaction suite-model suite-sampler suite-shape suite-capabilities
	rm -f suite-state suite-capi suite-ensemble suite-monotone suite-level_shift
	rm -f suite-alloc suite-fuzz suite-nmath suite-frequency suite-pgdensity
	rm -f suite-pgdraw suite-pgstep suite-pgfreed suite-pgrows suite-sweep_check
	rm -f suite-marks suite-rowpass suite-treefits suite-rowtest suite-bridge_core
	rm -f suite-leafmap suite-cells
	rm -f assert.counted.o common.counted.o engine.counted.o test_cells.counted.o
	rm -f assert.counted.d common.counted.d engine.counted.d test_cells.counted.d
	rm -f suite-fit_draws
	rm -f suite-response_facts suite-pgunit suite-exponential suite-normal
	rm -f suite-gammarows suite-gammablock
	rm -f main.o assert.o common.o engine.o test_data.o test_tree.o test_scan.o test_grow.o
	rm -f test_dart.o test_moves.o test_interaction.o test_model.o test_sampler.o test_shape.o
	rm -f test_state.o test_capi.o test_ensemble.o test_monotone.o
	rm -f test_level_shift.o test_capabilities.o
	rm -f test_alloc.o test_fuzz.o test_nmath.o test_frequency.o test_pgdensity.o
	rm -f test_pgdraw.o test_pgstep.o test_pgfreed.o test_pgrows.o test_pgunit.o
	rm -f test_exponential.o test_normal.o test_gammarows.o
	rm -f test_gammablock.o
	rm -f test_sweep_check.o test_marks.o test_rowpass.o test_treefits.o
	rm -f test_rowtest.o test_fit_draws.o test_leafmap.o
	rm -f test_response_facts.o test_byte_scan.o test_tree_rows.o
	rm -f test_bridge_core.o bridge_core.o refusal.o captured_error.o
	rm -f sampler_build.o C_interface.o host_standalone.o
	rm -f main.d assert.d common.d engine.d test_data.d test_tree.d test_scan.d test_grow.d
	rm -f test_dart.d test_moves.d test_interaction.d test_model.d test_sampler.d test_shape.d
	rm -f test_state.d test_capi.d test_ensemble.d test_monotone.d
	rm -f test_level_shift.d test_capabilities.d
	rm -f test_alloc.d test_fuzz.d test_nmath.d test_frequency.d test_pgdensity.d
	rm -f test_pgdraw.d test_pgstep.d test_pgfreed.d test_pgrows.d test_pgunit.d
	rm -f test_exponential.d test_normal.d test_gammarows.d
	rm -f test_gammablock.d
	rm -f test_sweep_check.d test_marks.d test_rowpass.d test_treefits.d
	rm -f test_rowtest.d test_fit_draws.d test_leafmap.d
	rm -f test_response_facts.d test_byte_scan.d test_tree_rows.d
	rm -f test_bridge_core.d bridge_core.d refusal.d captured_error.d
	rm -f sampler_build.d C_interface.d host_standalone.d
	rm -rf test_bartcore.dSYM
	rm -f build-standalone/nmath/bd0.o build-standalone/nmath/chebyshev.o
	rm -f build-standalone/nmath/choose.o
	rm -f build-standalone/nmath/cospi.o build-standalone/nmath/d1mach.o
	rm -f build-standalone/nmath/dgamma.o build-standalone/nmath/dnorm.o
	rm -f build-standalone/nmath/dpois.o build-standalone/nmath/dt.o
	rm -f build-standalone/nmath/fmax2.o build-standalone/nmath/fmin2.o
	rm -f build-standalone/nmath/gamma.o build-standalone/nmath/i1mach.o
	rm -f build-standalone/nmath/lbeta.o build-standalone/nmath/lgamma.o
	rm -f build-standalone/nmath/lgammacor.o build-standalone/nmath/pbeta.o
	rm -f build-standalone/nmath/pgamma.o
	rm -f build-standalone/nmath/pt.o build-standalone/nmath/qchisq.o
	rm -f build-standalone/nmath/qgamma.o build-standalone/nmath/qnorm.o
	rm -f build-standalone/nmath/qt.o build-standalone/nmath/stirlerr.o
	rm -f build-standalone/nmath/toms708.o build-standalone/nmath/libnmath.a
	rm -f build-standalone/misc/linearAlgebra.o build-standalone/misc/moments.o
	rm -f build-standalone/misc/logGamma.o
	rm -f build-standalone/misc/simd.o
	rm -f build-standalone/misc/thread.o build-standalone/misc/linearAlgebra_neon.o
	rm -f build-standalone/misc/linearAlgebra_avx.o
	rm -f build-standalone/misc/libmisc.a
	rm -f build-standalone/external/pnorm.o build-standalone/external/pnorm.d
	rm -f build-standalone/external/randomBase.o build-standalone/external/randomBase.d
	rm -f build-standalone/external/randomNorm.o build-standalone/external/randomNorm.d
	rm -f build-standalone/external/random.o build-standalone/external/random.d
	rm -f build-standalone/external/io_standalone.o build-standalone/external/io_standalone.d
	rm -f build-standalone/external/libexternal.a
	rm -f build-standalone/standalone_math build-standalone/standalone_math.o
	rm -f build-standalone/standalone_math.d
	rm -f build-standalone/engine.o build-standalone/engine.d
	rm -f build-standalone/shipped/bridge_core.o build-standalone/shipped/bridge_core.d
	rm -f build-standalone/shipped/refusal.o build-standalone/shipped/refusal.d
	rm -f build-standalone/shipped/captured_error.o build-standalone/shipped/captured_error.d
	rm -f build-standalone/shipped/sampler_build.o build-standalone/shipped/sampler_build.d
	rm -f build-standalone/shipped/C_interface.o build-standalone/shipped/C_interface.d
	rm -f build-standalone/shipped/host_standalone.o build-standalone/shipped/host_standalone.d
	rm -f build-standalone/shipped/standalone_consumer build-standalone/shipped/consumer.txt
	rm -f build-standalone/shipped/standalone_consumer.o build-standalone/shipped/standalone_consumer.d
	rm -f build-standalone/shipped/spec_append build-standalone/shipped/spec_append_released.o
	rm -f build-standalone/shipped/spec_append_released.d
	rm -f build-standalone/appended/dbarts/dbarts.h build-standalone/appended/dbarts/dbarts.h.new
	rm -f build-standalone/appended/C_interface.cpp build-standalone/appended/C_interface.cpp.new
	rm -f build-standalone/appended/bridge_core.cpp build-standalone/appended/bridge_core.cpp.new
	rm -f build-standalone/appended/bridge_core.o build-standalone/appended/bridge_core.d
	rm -f build-standalone/appended/refusal.o build-standalone/appended/refusal.d
	rm -f build-standalone/appended/captured_error.o build-standalone/appended/captured_error.d
	rm -f build-standalone/appended/sampler_build.o build-standalone/appended/sampler_build.d
	rm -f build-standalone/appended/C_interface.o build-standalone/appended/C_interface.d
	rm -f build-standalone/appended/host_standalone.o build-standalone/appended/host_standalone.d
	rm -f build-standalone/appended/released_consumer build-standalone/appended/standalone_consumer
	rm -f build-standalone/appended/standalone_consumer.o build-standalone/appended/standalone_consumer.d
	rm -f build-standalone/appended/spec_append build-standalone/appended/spec_append.o
	rm -f build-standalone/appended/spec_append.d build-standalone/appended/appended.txt
	@# a directory still holding a file this list does not name fails here
	if [ -d build-standalone/nmath ]; then rmdir build-standalone/nmath; fi
	if [ -d build-standalone/misc ]; then rmdir build-standalone/misc; fi
	if [ -d build-standalone/external ]; then rmdir build-standalone/external; fi
	if [ -d build-standalone/shipped ]; then rmdir build-standalone/shipped; fi
	if [ -d build-standalone/appended/dbarts ]; then rmdir build-standalone/appended/dbarts; fi
	if [ -d build-standalone/appended ]; then rmdir build-standalone/appended; fi
	if [ -d build-standalone ]; then rmdir build-standalone; fi

.PHONY: all header-compiles bridge-core-standalone run launcher-check clean standalone-math r-math-symbols signgam-free standalone-config standalone-consumer spec-append standalone-draws FORCE
