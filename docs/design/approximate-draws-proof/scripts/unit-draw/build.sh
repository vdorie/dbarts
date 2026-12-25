#!/bin/bash
# build.sh <outdir> <checkout of dbarts at 324dfc7c4, with ./configure run in it>: the simulation programs, one per
# mutant, from the package's sources; one core. That commit is the last before the draw
# went in, which is what make_random.py puts in.
R=$(cd "$2" && pwd); O=$1; H=$(cd $(dirname $0) && pwd); mkdir -p $O; cd $O
python3 $H/make_random.py $R/src/external/random.c random-l2.c || exit 1
I="-DDBARTS_HOST_STANDALONE -DMATHLIB_STANDALONE -include $R/standalone/nmath/prefix.h -I$R/src/include -I$R/src/external -I$R/src -I$R/standalone/nmath/include -I$R/standalone/nmath"
S="$R/src/external/randomBase.c $R/src/external/randomNorm.c $R/src/external/pnorm.c $H/stub.c $(ls $R/standalone/nmath/*.c)"
for f in $S; do cc -w -O2 $I -c $f || exit 1; done
cc -w -O2 $I -c $H/sim.c -o sim.o || exit 1
objs=$(for f in $S; do echo $(basename $f .c).o; done)
for v in NONE RATE CENTER SQUARE TILT LOWER UPPER ROOT SURE; do
  cc -w -O2 $I -DMUT_$v -c random-l2.c -o r-$v.o && cc -o sim-$v sim.o r-$v.o $objs -lm || exit 1
done
cc -w -O2 $I -DALT_INVERSION -c random-l2.c -o r-ALT.o && cc -o sim-ALT sim.o r-ALT.o $objs -lm || exit 1
cp $R/src/external/random.c main-random.c
echo 'double tail_probability(double z) { return pgTailProbability(z); }' >> main-random.c
cc -w -O2 $I -c main-random.c -o r-MAIN.o && cc -o sim-MAIN sim.o r-MAIN.o $objs -lm || exit 1
cc -w -O2 $I -c $H/callers.c -o callers.o && cc -o callers callers.o r-NONE.o $objs -lm || exit 1
