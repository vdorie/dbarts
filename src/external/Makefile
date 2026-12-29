INCLUDE_DIR=../include

PKG_CPPFLAGS=-I$(INCLUDE_DIR) $(PTHREAD_CPPFLAGS)

LOCAL_SOURCES=io.c pnorm.c randomBase.c randomNorm.c random.c
LOCAL_OBJECTS=io.o pnorm.o randomBase.o randomNorm.o random.o

all : library

library : $(LOCAL_OBJECTS)
	$(AR) $(ARFLAGS) ../external.a $(LOCAL_OBJECTS)

clean :
	@-rm -f config.h
	@-rm -f *.o
	@-rm -f *.a

rebuild : clean all

$(INCLUDE_DIR)/external/io.h :
$(INCLUDE_DIR)/external/nmath.h :
$(INCLUDE_DIR)/external/R.h : $(INCLUDE_DIR)/misc/stddef.h
$(INCLUDE_DIR)/external/random.h : $(INCLUDE_DIR)/misc/stddef.h
$(INCLUDE_DIR)/external/Rinternals.h : $(INCLUDE_DIR)/misc/stddef.h
$(INCLUDE_DIR)/external/stats.h : $(INCLUDE_DIR)/external/nmath.h

io.o : io.c $(INCLUDE_DIR)/external/io.h
	$(CC) $(ALL_CPPFLAGS) $(ALL_CFLAGS) -c io.c -o io.o

pnorm.o : pnorm.c $(INCLUDE_DIR)/external/nmath.h
	$(CC) $(ALL_CPPFLAGS) $(R_CFLAGS) -c pnorm.c -o pnorm.o

random.o : random.c normalStrips.h poissonHat.h polyaGammaTail.h rng_internal.h $(INCLUDE_DIR)/external/random.h $(INCLUDE_DIR)/external/nmath.h
	$(CC) $(ALL_CPPFLAGS) $(ALL_CFLAGS) -c random.c -o random.o

randomBase.o : randomBase.c rng_internal.h $(INCLUDE_DIR)/external/random.h
	$(CC) $(ALL_CPPFLAGS) $(ALL_CFLAGS) -c randomBase.c -o randomBase.o

randomNorm.o : randomNorm.c normalZiggurat.h rng_internal.h $(INCLUDE_DIR)/external/random.h $(INCLUDE_DIR)/external/io.h
	$(CC) $(ALL_CPPFLAGS) $(ALL_CFLAGS) -c randomNorm.c -o randomNorm.o

