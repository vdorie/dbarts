# Requires an in-place package build first (R CMD INSTALL . leaves src/*.a).

CC ?= cc
CXX ?= c++
OPT ?= -O2 -g
CPPFLAGS += -I../../src/include

MISC_LIB := ../../src/misc.a

all: bench

bench: bench.c partition_u8.c partition_u8.h $(MISC_LIB)
	$(CC) $(OPT) $(CPPFLAGS) -o $@ bench.c partition_u8.c $(MISC_LIB) -lpthread -lm

grow_from_root: grow_from_root.cpp ../../src/bartcore/rowpass.hpp $(MISC_LIB)
	$(CXX) $(OPT) -std=c++20 $(CPPFLAGS) -I../../src -o $@ grow_from_root.cpp $(MISC_LIB) -lpthread -lm

sparse: sparse.c $(MISC_LIB)
	$(CC) $(OPT) $(CPPFLAGS) -o $@ sparse.c $(MISC_LIB) -lpthread -lm

monotone_count: monotone_count.cpp
	$(CXX) $(OPT) -std=c++17 -o $@ monotone_count.cpp

monotone_ratio: monotone_ratio.cpp
	$(CXX) $(OPT) -std=c++17 -o $@ monotone_ratio.cpp

# The certified Polya-Gamma step against the exact sum (src/bartcore/pgstep.hpp):
# pg_step from fixed points, pg_region the break-even region from running chains;
# external.a's rng references the R API, so libR is linked (never called here).
EXTERNAL_LIB := ../../src/external.a
PG_HEADERS := ../../src/bartcore/pgstep.hpp ../../src/bartcore/pgbounds.hpp ../../src/bartcore/pgdensity.hpp \
  ../../src/bartcore/ddouble.hpp
pg_step: pg_step.cpp $(PG_HEADERS) $(EXTERNAL_LIB) $(MISC_LIB)
	$(CXX) $(OPT) -std=c++20 $(CPPFLAGS) -I../../src -o $@ pg_step.cpp $(EXTERNAL_LIB) $(MISC_LIB) ../../src/rc.a \
	  $(shell R CMD config --ldflags) -lm
pg_region: pg_region.cpp $(PG_HEADERS) $(EXTERNAL_LIB) $(MISC_LIB)
	$(CXX) $(OPT) -std=c++20 $(CPPFLAGS) -I../../src -o $@ pg_region.cpp $(EXTERNAL_LIB) $(MISC_LIB) ../../src/rc.a \
	  $(shell R CMD config --ldflags) -lm

# The linear leaf's two factors, compiled as R CMD INSTALL compiles the
# engine: R's CXX20 compiler, standard and flags, the PIC flag, and the
# package's own preprocessor and contraction flags from src/Makevars.
R_CXX20 := $(shell R CMD config CXX20 2>/dev/null)
R_CXX20STD := $(shell R CMD config CXX20STD 2>/dev/null)
R_CXX20FLAGS := $(shell R CMD config CXX20FLAGS 2>/dev/null)
R_CXXPICFLAGS := $(shell R CMD config CXXPICFLAGS 2>/dev/null)
R_CPPFLAGS := $(shell R CMD config --cppflags 2>/dev/null)
R_LDFLAGS := $(shell R CMD config --ldflags 2>/dev/null)
FP_CONTRACT := $(shell sed -n 's/^FP_CONTRACT_CXXFLAG=//p' ../../src/Makevars 2>/dev/null)
LEAF_FLAGS := $(R_CXX20STD) -DNDEBUG -pthread $(R_CXXPICFLAGS) $(R_CXX20FLAGS) $(FP_CONTRACT)
SHA ?= $(shell git rev-parse --short HEAD 2>/dev/null)
# bytes of padding ahead of the code, to time it under another layout
LAYOUT_PAD ?= 0
ENGINE_LIBS := ../../src/misc.a ../../src/external.a ../../src/rc.a

linear_leaf_factor: linear_leaf_factor.cpp $(wildcard ../../src/bartcore/*.hpp) $(ENGINE_LIBS)
	$(R_CXX20) $(LEAF_FLAGS) -I../../src/include -I../../src $(R_CPPFLAGS) \
	  '-DBENCH_FLAGS="$(R_CXX20) $(LEAF_FLAGS)"' '-DBENCH_SHA="$(SHA)"' \
	  -DBENCH_LAYOUT_PAD=$(LAYOUT_PAD) \
	  -o $@ linear_leaf_factor.cpp $(ENGINE_LIBS) $(R_LDFLAGS)

$(MISC_LIB):
	@echo "error: $(MISC_LIB) not found; run 'R CMD INSTALL .' from the package root first" >&2; exit 1

clean:
	rm -f bench sparse grow_from_root monotone_count monotone_ratio pg_step linear_leaf_factor pg_region

.PHONY: all clean
