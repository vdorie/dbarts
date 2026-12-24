# Quantiles k/1000 of X = 4 omega, omega ~ PG(1, psi), by Talbot inversion of
# cosh(z) / (s cosh sqrt(z^2 + 2 s)), from the Laplace transform alone.
# usage: exact.py psi out
import sys
from mpmath import mp, mpf, mpc, cosh, sqrt, exp, cot, pi
mp.dps = 70
psi = mpf(sys.argv[1]); z = abs(psi) / 2; cz = cosh(z)
def nodes(M):
    out = []
    for k in range(1, M):
        th = k * pi / M; c = cot(th)
        out.append((th * mpc(c, 1), 1 + mpc(0, 1) * (th + (th * c - 1) * c)))
    return out
N = {M: nodes(M) for M in (40, 56)}
def inv(x, M):
    r = mpf(2 * M) / (5 * x)
    F = lambda s: cz / cosh(sqrt(z * z + 2 * s))
    v = F(mpc(r)) * exp(r * x) / 2
    d = v.real; c = (v / r).real
    for g, w in N[M]:
        s = r * g; v = exp(x * s) * F(s) * w
        d += v.real; c += (v / s).real
    return c * r / M, d * r / M      # distribution function, density
worst = mpf(0)
def cdf(x):
    global worst
    a = inv(x, 56)[0]; worst = max(worst, abs(a - inv(x, 40)[0])); return a
mean = mp.tanh(z) / z if z else mpf(1)
x = mean / 20
lo = x
while inv(lo, 40)[0] > mpf(1) / 1000: lo /= 1.2
x = lo
qs = []
for k in range(1, 1000):
    q = mpf(k) / 1000
    a, b = x, None
    y = x
    for it in range(200):
        F, f = inv(y, 40)
        if F < q: a = y
        else: b = y
        step = (q - F) / f if f > 0 else None
        if step is not None and abs(step) < mpf(10) ** -22 * y: break
        n = y + step if step is not None else None
        if n is None or n <= a or (b is not None and n >= b):
            n = (a + b) / 2 if b is not None else a * mpf('1.3')
        y = n
    x = y; qs.append(y)
with open(sys.argv[2], 'w') as fh:
    fh.write('%s\n' % mp.nstr(cdf(mpf(16) / 25), 25))
    for y in qs: fh.write('%s\n' % mp.nstr(y, 25))
for k in range(0, 999, 37): cdf(qs[k]); assert abs(cdf(qs[k]) - mpf(k + 1) / 1000) < mpf(10) ** -18
print(sys.argv[1], 'F(0.64) =', mp.nstr(cdf(mpf(16) / 25), 20), 'q1 q500 q999 =', *(mp.nstr(qs[i], 15) for i in (0, 499, 998)), 'two contours differ by at most', mp.nstr(worst, 3))
