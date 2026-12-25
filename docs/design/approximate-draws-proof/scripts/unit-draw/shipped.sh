#!/bin/bash
# shipped.sh <outdir>: sim.c and callers.c on the draws as this checkout has them, and their runs; a few minutes on one
# core. Needs ./configure run in the checkout.
H=$(cd $(dirname $0) && pwd); R=$(cd $H/../../../../.. && pwd); mkdir -p $1; cd $1
I="-DDBARTS_HOST_STANDALONE -DMATHLIB_STANDALONE -include $R/standalone/nmath/prefix.h -I$R/src/include -I$R/src/external -I$R/src -I$R/standalone/nmath/include -I$R/standalone/nmath"
I="$I -DEXT_RNG_STANDARD_NORMAL_INVERSION=EXT_RNG_STANDARD_NORMAL_ZIGGURAT"
cp $R/src/external/random.c shipped-random.c
cat >> shipped-random.c <<'C'
double tail_probability(double z) { return pgTailProbability(z); }
double expo(ext_rng* g) { return simulateStandardExponential(g); }
C
S="$R/src/external/randomBase.c $R/src/external/randomNorm.c $R/src/external/pnorm.c $H/stub.c $(ls $R/standalone/nmath/*.c)"
for f in $S shipped-random.c $H/sim.c $H/callers.c; do cc -w -O2 $I -c $f || exit 1; done
objs=$(for f in $S shipped-random.c; do echo $(basename $f .c).o; done)
cc -o sim-SHIPPED sim.o $objs -lm && cc -o callers callers.o $objs -lm || exit 1
./callers 11 2000000 > callers-shipped.out
./sim-SHIPPED 20261223 $H/cells.txt 50000000 > sim-shipped.txt
: > sums.txt; sd=40
for psi in 0 2.5 3.2 12; do for b in 2 5 50; do sd=$((sd+1)); ./sim-SHIPPED sum $sd $psi $b $((20000000/b)) >> sums.txt; done; done
python3 $H/judge.py sim-shipped.txt > sim-shipped.out; python3 $H/sums.py sums.txt > sums-shipped.out
