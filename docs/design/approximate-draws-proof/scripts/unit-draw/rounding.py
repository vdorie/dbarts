"""The accept tests' thresholds in binary64 (Python's floats, unfused) against ball arithmetic, over 400,000 uniforms of
the generator's grid and its ends. Usage: python3 rounding.py > rounding.out"""
from exact import *
import math, random
ctx.prec = 120
random.seed(7)
D = lambda a: float(a.mid())
us = [2.0 ** -33, 2.0 ** -32, 1 - 2.0 ** -32, 0.5] + [2.0 ** -32 * random.randrange(1, 2 ** 32) for _ in range(200000)]
us += [2.0 ** -32 * random.randrange(1, 2 ** random.randrange(1, 32)) for _ in range(200000)]
LAM = arb(1.8042472); wt = wx = wl = wh = 0.0; xmin = 1; xmax = 0
for i, U in enumerate(us):
    z = random.uniform(0, 1.5625) if i % 10 else random.choice((0.0, 1.5624999999999998))
    n = 1.25 + -math.log(U) / 1.8042472; d = n - 1.8042472; x = 1.0 / (n * n); v = 0.5 * (d * d + z * z * x)
    N = arb(1.25) - arb(U).log() / LAM; X = 1 / (N * N); V = ((N - LAM) ** 2 + arb(z) ** 2 * X) / 2; E = (-V).exp()
    wt = max(wt, abs(D(arb(math.exp(-v)) - E))); wx = max(wx, abs(D(arb(x) / X - 1)))
    lo = 1.0 - v - 1e-12; hi = 1.0 - v + 0.5 * v * v + 1e-12
    if lo > 0: wl = max(wl, D(arb(lo) - E))                      # has to stay negative
    if hi < 1: wh = max(wh, D(E - arb(hi)))
    xmin = min(xmin, x); xmax = max(xmax, x)
print("largest |computed - exact| threshold of the head's step:", wt)
print("largest relative error of its x:", wx, "  range of x:", xmin, xmax, "  below or at 0.64:", xmax <= 0.64)
print("largest (lower squeeze - exp(-v)) and (exp(-v) - upper squeeze), both to be at most 0:", wl, wh)
w = 0.0
for i in range(100000):
    left = i % 2; x = random.uniform(0.0008, 0.64) if left else 0.64 + random.expovariate(1.23) + 1e-9
    c = lambda n: math.pi * (n + .5) * (math.pow(2 / (math.pi * x), 1.5) * math.exp(-2 * (n + .5) ** 2 / x) if left else math.exp(-.5 * (n + .5) ** 2 * math.pi ** 2 * x))
    r = 1 - c(1) / c(0) + c(2) / c(0); L = bool(left)
    w = max(w, abs(D(arb(r) - f0(x, L) / coef(0, arb(x), L))))
print("largest error of the computed f / a_0, three terms:", w)
wm = 0.0; bad = 0; xl = 1
for i in range(200000):                                          # the two-root draw's smaller root
    p = 2.0 ** -60 * random.randrange(1, 2 ** random.randrange(2, 61)); 
    y = random.choice((8.77, 8.3, random.uniform(0, 8.77), abs(random.gauss(0, 1)))) ** 2
    z = random.choice((1.5625, random.uniform(1.5625, 25), 10 ** random.uniform(0.2, 153.6))); mu = 1.0 / z; m = mu * y
    x = mu + 0.5 * mu * m - 0.5 * mu * math.sqrt(4 * m + m * m)
    M = 1 / arb(z); q = arb(y); X = M + M * M * q / 2 - M / 2 * (4 * M * q + (M * q) ** 2).sqrt()
    bad += not x > 0; wm = max(wm, abs(D(arb(x) / X - 1)))
print("two-root draw: largest relative error of the smaller root over |N| <= 8.77:", wm, "  not above 0:", bad)
