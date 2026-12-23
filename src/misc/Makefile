BOOL,true = true
BOOL,1 = true
BOOL,false = false
BOOL,0 = false
BOOL, = true
OR,true,true  = true
OR,true,false = true
OR,false,true = true
OR,false,false = false

have.sse2.test, = false
have.sse2 = $(BOOL,$(have.sse2.test,$(SSE2_FLAG)))

have.avx.test, = false
have.avx = $(BOOL,$(have.avx.test,$(AVX_FLAG)))

have.neon.test, = false
have.neon = $(BOOL,$(have.neon.test,$(NEON_FLAG)))

INCLUDE_DIR=../include

PKG_CPPFLAGS=-I$(INCLUDE_DIR) $(PTHREAD_CPPFLAGS)

simd.source.sse2.true = linearAlgebra_sse2.c moments_sse2.c
simd.source.sse2.false =
simd.source.sse2 = $(simd.source.sse2.$(have.sse2))

simd.source.avx.true = linearAlgebra_avx.c
simd.source.avx.false =
simd.source.avx = $(simd.source.sse2) $(simd.source.avx.$(have.avx))

simd.source.neon.true = linearAlgebra_neon.c
simd.source.neon.false = 
simd.source.neon = $(simd.source.neon.$(have.neon))

simd.sources = $(simd.source.avx) $(simd.source.neon)
simd.objects = $(simd.sources:.c=.o)

LOCAL_SOURCES=linearAlgebra.c logGamma.c moments.c simd.c thread.c $(simd.sources)
LOCAL_OBJECTS=linearAlgebra.o logGamma.o moments.o simd.o thread.o $(simd.objects)

all : library

# The R package builds in place; a build elsewhere (the standalone recipe in
# tests/cpp) runs this file from its own directory with VPATH at this one and
# names its own archive, which is why every rule below reads $< and $@.
MISC_LIB = ../misc.a

library : $(LOCAL_OBJECTS)
	$(AR) $(ARFLAGS) $(MISC_LIB) $(LOCAL_OBJECTS)

clean :
	@-rm -f config.h
	@-rm -f *.o
	@-rm -f *.a

rebuild : clean all

$(INCLUDE_DIR)/misc/alloca.h : $(INCLUDE_DIR)/misc/stddef.h
$(INCLUDE_DIR)/misc/intrinsic.h :
$(INCLUDE_DIR)/misc/linearAlgebra.h : $(INCLUDE_DIR)/misc/stddef.h
$(INCLUDE_DIR)/misc/simd.h :
$(INCLUDE_DIR)/misc/stats.h : $(INCLUDE_DIR)/misc/stddef.h
$(INCLUDE_DIR)/misc/stddef.h :
$(INCLUDE_DIR)/misc/thread.h : $(INCLUDE_DIR)/misc/stddef.h

linearAlgebra.o : linearAlgebra.c $(INCLUDE_DIR)/misc/linearAlgebra.h
	$(CC) $(ALL_CPPFLAGS) $(ALL_CFLAGS) -c $< -o $@

linearAlgebra_sse2.true = $(CC) $(ALL_CPPFLAGS) $(ALL_CFLAGS) $(SSE2_FLAG) -c $< -o $@
linearAlgebra_sse2.false = touch $@
compile.linearAlgebra_sse2 = $(linearAlgebra_sse2.$(have.sse2))

linearAlgebra_sse2.o : linearAlgebra_sse2.c $(INCLUDE_DIR)/misc/linearAlgebra.h
	$(compile.linearAlgebra_sse2)

linearAlgebra_avx.true = $(CC) $(ALL_CPPFLAGS) $(ALL_CFLAGS) $(AVX_FLAG) -c $< -o $@
linearAlgebra_avx.false = touch $@
compile.linearAlgebra_avx = $(linearAlgebra_avx.$(have.avx))

linearAlgebra_avx.o : linearAlgebra_avx.c $(INCLUDE_DIR)/misc/linearAlgebra.h
	$(compile.linearAlgebra_avx)

linearAlgebra_neon.true = $(CC) $(ALL_CPPFLAGS) $(ALL_CFLAGS) -c $< -o $@
linearAlgebra_neon.false = touch $@
compile.linearAlgebra_neon = $(linearAlgebra_neon.$(have.neon))

linearAlgebra_neon.o : linearAlgebra_neon.c $(INCLUDE_DIR)/misc/linearAlgebra.h
	$(compile.linearAlgebra_neon)

logGamma.o : logGamma.c $(INCLUDE_DIR)/misc/stats.h
	$(CC) $(ALL_CPPFLAGS) $(ALL_CFLAGS) -c $< -o $@

moments.o : moments.c $(INCLUDE_DIR)/misc/stats.h $(INCLUDE_DIR)/misc/simd.h
	$(CC) $(ALL_CPPFLAGS) $(ALL_CFLAGS) -c $< -o $@

moments_sse2.true = $(CC) $(ALL_CPPFLAGS) $(ALL_CFLAGS) $(SSE2_FLAG) -c $< -o $@
moments_sse2.false = touch $@
compile.moments_sse2 = $(moments_sse2.$(have.sse2))

moments_sse2.o : moments_sse2.c $(INCLUDE_DIR)/misc/stats.h
	$(compile.moments_sse2)

simd.o : simd.c $(INCLUDE_DIR)/misc/simd.h
	$(CC) $(ALL_CPPFLAGS) $(ALL_CFLAGS) -c $< -o $@

thread.o : thread.c $(INCLUDE_DIR)/misc/thread.h pthread.h
	$(CC) $(ALL_CPPFLAGS) $(ALL_CFLAGS) -c $< -o $@
