set -e
cd "$1"
python3 patch.py
diff src/random.c src/random_new.c > out/patched-random.diff || true
I="-Isrc/include -Isrc -DDBARTS_HOST_STANDALONE -DHAVE_CLOCK_GETTIME -DHAVE_GETTIMEOFDAY -DHAVE_UNISTD_H"
for f in random_new randomBase randomNorm pnorm; do gcc -O2 -w $I -c src/$f.c -o $f.o; done
gcc -O2 -c shim.c -o shim.o
O="random_new.o randomBase.o randomNorm.o pnorm.o shim.o"
g++ -O2 -std=gnu++17 $I sim.cpp $O -o sim -L/usr/lib/R/lib -lR -Wl,-rpath,/usr/lib/R/lib -lquadmath
g++ -O2 -std=gnu++17 $I same.cpp $O -o same -L/usr/lib/R/lib -lR -Wl,-rpath,/usr/lib/R/lib -lquadmath
gcc -O2 -fPIC -shared src/pnorm.c -Isrc/include -Isrc -o libpn.so -lm
