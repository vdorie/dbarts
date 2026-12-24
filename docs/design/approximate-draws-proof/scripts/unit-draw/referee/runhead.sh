cd "$1"
export PYTHONPATH=lib
q() { for z in $1; do python3 quadp.py h $z q/h$z; done; }
q "0 0.5 1.25" & q "1.5624 1.5625 2.5" & q "6 20" & wait
lane() { for a in $1; do z=${a%:*}; ./sim h $z 1000000000 ${a#*:} q/h$z; done; }
lane "0:4001 1.25:4002 2.5:4003" > out/head-a.txt & lane "0.5:4004 1.5624:4005 6:4006" > out/head-b.txt & lane "1.5625:4007 20:4008" > out/head-c.txt & wait
cat out/head-?.txt
