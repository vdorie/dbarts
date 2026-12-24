#!/bin/bash
# run.sh <builddir> <outdir>: the runs of the note's appendix after build.sh, one after another on one core
B=$1; O=$2; H=$(cd $(dirname $0) && pwd); mkdir -p $O
$B/callers 11 2000000 > $O/callers.out
$B/sim-NONE 20261223 $H/cells.txt 50000000 > $O/sim-new.txt
$B/sim-ALT 77 $H/cells.txt 20000000 > $O/sim-alt.txt
: > $O/sums.txt; sd=40
for psi in 0 2.5 3.2 12; do for b in 2 5 50; do sd=$((sd+1)); $B/sim-NONE sum $sd $psi $b $((20000000/b)) >> $O/sums.txt; done; done
for v in MAIN NONE ALT MAIN NONE ALT; do echo "== $v"; $B/sim-$v time 3 1000000; done > $O/time.out
for f in sim-new sim-alt; do python3 $H/judge.py $O/$f.txt > $O/$f.out; done; python3 $H/sums.py $O/sums.txt > $O/sums.out
