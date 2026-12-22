"""Write the math library's reference table, inst/tinytest/fixtures/mathlib-refs.csv, read by
inst/tinytest/test-math-library.R: the arguments at which the package's C library is called and each function's
value at 200 digits, rounded to a double-double, with the check the Polya-Gamma bounds assume of the library:

- rel: within 2^-51 relative of a normal result (exp, expm1, log, log1p, sinh, cosh, tanh, atan2; sin on
  |x| <= 1/2; cos and tan on [0, pi/2 - 2^-15]);
- abs: within 2^-51 absolutely (sin and cos at |x| from 2^-30 to 2^16, kTrigLimit in
  src/bartcore/pgdensity.hpp, past which neither is called), and for exp within 2^-1074 at subnormal results and
  results that underflow to 0;
- overflow: exp's result +inf only where the value is at least (1 - 2^-51) times the largest double.

Each function takes 64 arguments drawn log-uniformly over its range, and the ends; sin and cos take 16 more in
[2^15, 2^16], and the doubles nearest their last four zeros below 2^16, of either sign. A library that reduces its
argument with a short pi errs in proportion to the argument, and that error reaches the result whole where the slope
is 1 or -1, at a zero; so these are its worst arguments. Arguments are exact doubles, written as hex floats, which R
reads exactly.

Usage, from this folder, in the environment of ../requirements.txt:
    python3 -B gen_mathlib_refs.py ../../../../inst/tinytest/fixtures/mathlib-refs.csv"""
import math, random, sys
import mpmath as mp

mp.mp.dps = 200
N = 64
TRIG_LIMIT = 2.0 ** 16
rng = random.Random(20261215)
top = random.Random(20261221)
nearLimit = [v if top.random() < 0.5 else -v for v in (top.uniform(TRIG_LIMIT / 2, TRIG_LIMIT) for _ in range(N // 4))]
nearLimit += [TRIG_LIMIT, -TRIG_LIMIT]
lastSin = int(mp.floor(TRIG_LIMIT / mp.pi))  # sin's zeros are k pi, cos's (k + 1/2) pi
lastCos = int(mp.floor(TRIG_LIMIT / mp.pi - mp.mpf(1) / 2))
sinZeros = [sign * float(k * mp.pi) for k in range(lastSin - 3, lastSin + 1) for sign in (1, -1)]
cosZeros = [sign * float((k + mp.mpf(1) / 2) * mp.pi) for k in range(lastCos - 3, lastCos + 1) for sign in (1, -1)]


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


def add(fn, f, xs, check, ys=None):
    for i, x in enumerate(xs):
        y = None if ys is None else ys[i]
        v = f(mp.mpf(x)) if y is None else f(mp.mpf(y), mp.mpf(x))
        hi, lo = dd(v)
        rows.append((fn, x, 0.0 if y is None else y, hi, lo, check))


# exp: normal results, x in [-708, 709]; subnormal results, x in [-744.4, -708.4]; underflow to 0; next to
# overflow
add('exp', mp.exp, [signed(logUniform(1e-20, 708.0)) for _ in range(N)] + [-708.0, 709.0, 0.0], 'rel')
add('exp', mp.exp, [rng.uniform(-745.13, -708.4) for _ in range(N // 4)] + [-745.2, -800.0], 'abs')
add('exp', mp.exp, [709.78, 709.7827128933839, 709.7827128933840, 709.79, 710.0, 1000.0], 'overflow')
add('expm1', mp.expm1, [signed(logUniform(1e-300, 700.0)) for _ in range(N)] + [-50.0, 1e-310], 'rel')
add('log', mp.log, [logUniform(1e-300, 1e300) for _ in range(N)] + [0.5, 2.0, 1.0 + 2.0 ** -52, 1e-310], 'rel')
add('log1p', mp.log1p,
    [signed(logUniform(1e-300, 0.999)) for _ in range(N // 2)] + [logUniform(1.0, 1e300) for _ in range(N // 2)] +
    [-0.5, 1e-310], 'rel')
add('sinh', mp.sinh, [signed(logUniform(1e-300, 709.0)) for _ in range(N)], 'rel')
add('cosh', mp.cosh, [signed(logUniform(1e-300, 709.0)) for _ in range(N)], 'rel')
add('tanh', mp.tanh, [signed(logUniform(1e-300, 20.0)) for _ in range(N)] + [30.0], 'rel')
ax = [signed(logUniform(1e-150, 1e150)) for _ in range(N)]
ay = [signed(logUniform(1e-150, 1e150)) for _ in range(N)]
add('atan2', mp.atan2, ax + [1.0, -1.0, 1e-300], 'rel', ay + [1.0, 1.0, 1.0])
add('sin', mp.sin, [signed(logUniform(1e-300, 0.5)) for _ in range(N)], 'rel')
add('sin', mp.sin, [signed(logUniform(2.0 ** -30, TRIG_LIMIT)) for _ in range(N)] + nearLimit + sinZeros, 'abs')
add('cos', mp.cos, [signed(logUniform(2.0 ** -30, TRIG_LIMIT)) for _ in range(N)] + nearLimit + cosZeros, 'abs')
edge = math.pi / 2 - 2.0 ** -15
add('cos', mp.cos, [rng.uniform(0.0, edge) for _ in range(N)] + [0.0, edge], 'rel')
add('tan', mp.tan, [rng.uniform(0.0, edge) for _ in range(N)] + [0.0, edge], 'rel')

with open(sys.argv[1], 'w') as o:
    o.write('fn,x,y,hi,lo,check\n')
    for fn, x, y, hi, lo, check in rows:
        o.write(f'{fn},{hx(x)},{hx(y)},{hx(hi)},{hx(lo)},{check}\n')
print(f'wrote {sys.argv[1]}: {len(rows)} rows')
