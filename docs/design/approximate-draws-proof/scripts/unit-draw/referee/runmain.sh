# three lanes, 1e9 draws each, a seed of its own for each run
cd "$1"
lane() { for a in $1; do p=${a%:*}; s=${a#*:}; ./sim t $p 1000000000 $((1000 + s)) q/$p; ./sim p $p 1000000000 $((2000 + s)) q/$p; done; }
lane "0:1 3.12:2 12:3" > out/main-a.txt & lane "0.5:4 3.13:5 5:6" > out/main-b.txt & lane "1:7 2.5:8 40:9" > out/main-c.txt & wait
cat out/main-?.txt
