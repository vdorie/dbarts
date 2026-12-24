cd "$1"
lane() { for a in $1; do set -- $(echo $a | tr : ' '); ./sim $1 $2 1000000000 $3 q/$2; done; }
lane "m1:0:3001 m1:3.12:3002 m2:0:3003 m2:3.12:3010" > out/plant-a.txt & lane "m2:2.5:3004 m2:5:3005 m3:0.5:3006 m3:5:3011" > out/plant-b.txt & lane "m3:1:3007 m3:3.13:3008 m1:2.5:3009 m2:12:3012" > out/plant-c.txt & wait
cat out/plant-?.txt
