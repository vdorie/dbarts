"""Numerical support for the note, in ball arithmetic. Usage: python3 checks.py > checks.out (under a minute)"""
from exact import *
from flint import arb_series
import math
D = lambda a: float(a.mid())
up = lambda a: float(a.abs_upper())
zs = [i * 0.25 for i in range(0, 101)]                       # |psi| = 0, 0.5, ..., 50
A, LAM = arb(1.25), arb(1.8042472)
print("== constants")
t = 0.64
print("1.0 / 0.64 == 1.5625:", 1.0 / t == 1.5625, "  1.0 / (1.25 * 1.25) == 0.64:", 1.0 / (1.25 * 1.25) == t, "  1.25^2 == 1.5625:", 1.25 * 1.25 == 1.5625)
print("0.64 as a double less 0.64:", D(T - arb(16) / 25))
print("== Lemma theta: the two forms agree; largest |L - R| / R over x in 0.1 .. 3")
print(max(up(f0(arb(i) / 100, True) / f0(arb(i) / 100, False) - 1) for i in range(10, 301)))
print("== Lemma ratios: a_1 / a_0 at the split, each form:", D(3 * (-4 / T).exp()), D(3 * (-PI * PI * T).exp()))
print("   5 exp(-8 / t):", D(5 * (-8 / T).exp()), " 5 exp(-2 pi^2 t):", D(5 * (-2 * PI * PI * T).exp()))
print("== distribution function: the two forms at the split, and the total, over |psi| 0 .. 50")
worst = 0
for z in zs:
    w = arb(z); r = (2 * T).sqrt(); s = arb(0)
    for n in range(NT):
        h = arb(2 * n + 1) / 2; k = h * h * PI * PI / 2 + w * w / 2
        s += (-1) ** n * PI * h / k * (-k * T).exp()
    worst = max(worst, up(cdf(T, z) + w.cosh() * s - 1))
print("largest |F_L(t) + (1 - F_R(t)) - 1|:", worst)
def simpson(g, a, b, n):
    a, b = arb(a), arb(b); h = (b - a) / (2 * n)
    s = g(a) + g(b)
    for i in range(1, 2 * n): s += (4 if i % 2 else 2) * g(a + i * h)
    return s * h / 3
print("== Lemma masses: closed forms against quadrature; Robert's step's acceptance")
ctx.prec = 100
worst = 0; ac = []
for z in zs:
    tail, head = masses(z); w = arb(z); hi = 14 if z < 3 else 9
    # head in the variable n = 1 / sqrt(x): 4 int_1.25^inf phi(n) exp(-z^2 / (2 n^2)) dn
    q = simpson(lambda n: 4 * (-n * n / 2 - w * w / (2 * n * n)).exp() / (2 * PI).sqrt(), A, max(hi, 1.25 + z ** .5 + 9), 400)
    worst = max(worst, up(q / head - 1))
    if z <= 1.5: ac.append((z, D(LAM * (LAM * A - LAM * LAM / 2).exp() * (2 * PI).sqrt() / 4 * head)))
z = 1.5625; ac.append((z, D(LAM * (LAM * A - LAM * LAM / 2).exp() * (2 * PI).sqrt() / 4 * masses(z)[1])))
print("largest relative gap of the head's mass:", worst); print("acceptance of a try, by z:", ac)
print("inversion's acceptance at 1.5625:", D(masses(1.5625)[1] / masses(0)[1]))
land = lambda z: D(masses(z)[1] * arb(z).exp() / 2)
print("P(IG(1/z, 1) <= t) at z = 1.5625, 2, 4, 10, 25:", [land(z) for z in (1.5625, 2, 4, 10, 25)])
print("== outer acceptance: 1 / (cosh(z) (tail + head)): smallest over |psi| 0 .. 50 by 0.01")
m = min((D(1 / (arb(i / 200).cosh() * sum(masses(i / 200)))), i / 200) for i in range(0, 5001)); print(m)
print("== tail probability: the ball gap to the polynomial over all of [0, 4], and p at 4 and beyond")
C = [0.089383451025642824, -0.17156478980686871, 0.16060384545229592, -0.096965896397964213, 0.041932728627999356, -0.013568221274101958, 0.0032359123543702906, -0.00044821774410918881, -5.6800676937884823e-06]
ctx.prec = 128
def gap(s):
    k = PI * PI / 8 + s * s / 2; r = T.sqrt(); r2 = arb(2).sqrt()
    P = lambda y: (-y / r2).erfc() / 2
    H = 4 * k / PI * (k * T).exp() * ((-s).exp() * P((s * T - 1) / r) + s.exp() * P(-(s * T + 1) / r))
    x = s * s / 8 - 1; y = arb_series([C[8]], s.prec)
    for j in range(7, -1, -1): y = y * x + C[j]
    return 1 / (1 + H) - y
N, K, best = 1024, 8, 0
for i in range(N):
    mid, rad = arb(4 * (2 * i + 1)) / (2 * N), 2.0 / N
    c = gap(arb_series([mid, 1], K)); R = gap(arb_series([arb(mid, rad), 1], K + 1))
    e = arb(0, rad); s = R[K]                 # Taylor's polynomial at the center, the remainder's coefficient a ball
    for j in range(K - 1, -1, -1): s = s * e + c[j]
    u = up(s); assert u == u and 0 < u < 1; best = max(best, u)
print("sup |p - polynomial| on [0, 4] is at most", best)
def p(z): a, b = masses(z); return a / (a + b)
print("p(0), p(4):", D(p(0)), D(p(4)), " first z on a grid of 0.01 with p < 2^-33:", next(i / 100 for i in range(400, 2000) if p(i / 100) < arb(2) ** -33))
ctx.prec = 200
gapc = [(0, 0), (0, 0)]
for line in open("tail-grid.txt"):
    z, c = map(float.fromhex, line.split())
    e = p(z); d = abs(D(arb(c) - e)); gapc[0] = max(gapc[0], (d, z)); gapc[1] = max(gapc[1], (d / D(e), z))
print("computed p on z = 0 .. 25 by 0.001: largest absolute error (value, z), relative error:", gapc)
print("== the draw's density rebuilt from its parts, against PG(1, psi)'s: largest relative gap")
ctx.prec = 100
worst = 0; tot = 0
xs = [i / 40 for i in range(1, 120)]
for z in zs[::2]:
    w = arb(z); ph = p(z)
    # the head piece's normalizing constant for its own algorithm: Robert's step below 1.5625, the two-root draw above
    if z < 1.5625:
        rob = lambda n: LAM * (-LAM * (n - A)).exp() * (-(n - LAM) ** 2 / 2 - w * w / (2 * n * n)).exp()
        norm = simpson(rob, A, 14, 600)
        head = lambda x: rob(1 / x.sqrt()) / (2 * x * x.sqrt()) / norm
    else:
        mu = 1 / w; chi = lambda y: (-y / 2).exp() / (2 * PI * y).sqrt()
        def ig(x):       # density of the draw: the root x is chosen from y = (x - mu)^2 / (mu^2 x)
            y = (x - mu) ** 2 / (mu * mu * x); dy = abs(x * x - mu * mu) / (mu * mu * x * x)
            return chi(y) * dy * mu / (mu + x) if x < mu else chi(y) * dy * (1 - mu / (mu + mu * mu / x))
        nr = land(z); head = lambda x: ig(x) / nr
    kr = PI * PI / 8 + w * w / 2
    accept = 1 / (w.cosh() * sum(masses(z)))
    for x in xs:
        xx = arb(x)
        if x == 1 / z if z else False: continue
        g = (1 - ph) * head(xx) if xx <= T else ph * kr * (-kr * (xx - T)).exp()
        r = g * (f0(xx) / coef(0, xx, bool(xx <= T))) / accept / f(xx, z)
        worst = max(worst, abs(D(r) - 1))
print(worst)
print("== the always-accepting mutant: sup |F - F_mutant| by |psi| (in x at 400 points)")
for psi in (0, 1, 2.5, 5, 12):
    z = psi / 2; w = arb(z); tail, head = masses(z); tt = tail + head; d = 0
    for i in range(1, 400):
        x = arb(i) / 100; r = (2 * x).sqrt()
        if x <= T: G = ((-w).exp() * Phi((x * w - 1) / x.sqrt()) + w.exp() * Phi(-(x * w + 1) / x.sqrt())) * 2 / tt
        else: k = PI * PI / 8 + w * w / 2; G = 1 - PI / (2 * k) * (-k * x).exp() / tt
        d = max(d, abs(D(G - cdf(x, z))))
    print(psi, d)
