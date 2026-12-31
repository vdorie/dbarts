"""Write the math library's reference table, inst/tinytest/fixtures/mathlib-refs.csv, read by
inst/tinytest/test-math-library.R: the arguments at which the package's C library is called and each function's
value at 200 digits, rounded to a double-double, with the check the Polya-Gamma bounds assume of the library:

- rel: within 2^-51 relative of a normal result;
- abs: exp within 2^-1074 at subnormal results and results that underflow to 0;
- overflow: exp's result +inf only where the value is at least (1 - 2^-51) times the largest double.

Each function takes 64 arguments drawn log-uniformly over its range, and the ends. Arguments are exact doubles,
written as hex floats, which R reads exactly.

Usage, from this folder, in the environment of ../requirements.txt:
    python3 -B gen_mathlib_refs.py ../../../../inst/tinytest/fixtures/mathlib-refs.csv"""
import math, random, sys
import mpmath as mp

mp.mp.dps = 200
N = 64
rng = random.Random(20261215)


def logUniform(lo, hi):
    return math.exp(rng.uniform(math.log(lo), math.log(hi)))


def signed(v):
    return v if rng.random() < 0.5 else -v


def hx(v):
    return float(v).hex()


def dd(v):
    hi = float(v)
    if math.isinf(hi):
        return hi, 0.0
    return hi, float(v - mp.mpf(hi))


rows = []


def add(fn, f, xs, check):
    for x in xs:
        hi, lo = dd(f(mp.mpf(x)))
        rows.append((fn, x, hi, lo, check))


# exp: normal results, x in [-708, 709]; subnormal results, x in [-744.4, -708.4]; underflow to 0; next to
# overflow
add('exp', mp.exp, [signed(logUniform(1e-20, 708.0)) for _ in range(N)] + [-708.0, 709.0, 0.0], 'rel')
add('exp', mp.exp, [rng.uniform(-745.13, -708.4) for _ in range(N // 4)] + [-745.2, -800.0], 'abs')
add('exp', mp.exp, [709.78, 709.7827128933839, 709.7827128933840, 709.79, 710.0, 1000.0], 'overflow')
add('log', mp.log, [logUniform(1e-300, 1e300) for _ in range(N)] + [0.5, 2.0, 1.0 + 2.0 ** -52, 1e-310], 'rel')
add('log1p', mp.log1p,
    [signed(logUniform(1e-300, 0.999)) for _ in range(N // 2)] + [logUniform(1.0, 1e300) for _ in range(N // 2)] +
    [-0.5, 1e-310], 'rel')

with open(sys.argv[1], 'w') as o:
    o.write('fn,x,hi,lo,check\n')
    for fn, x, hi, lo, check in rows:
        o.write(f'{fn},{hx(x)},{hx(hi)},{hx(lo)},{check}\n')
print(f'wrote {sys.argv[1]}: {len(rows)} rows')
