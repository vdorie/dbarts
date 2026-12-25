"""Three numbers: the outer acceptance enclosed over all z >= 0; the shift of a sum of draws in units of its sd; the
size of the error "a refusal goes back to the same piece". Usage: python3 referee_checks.py > referee_checks.out"""
from exact import *
from flint import arb_series
from math import sqrt, tanh, cosh, exp, pi
ctx.prec = 100
S, R2 = T.sqrt(), arb(2).sqrt()
def c(z):                 # cosh(z) (P + Q), z a series
    k = PI * PI / 8 + z * z / 2; F = lambda y: (-y / R2).erfc() / 2; ch = (z.exp() + (-z).exp()) / 2
    return ch * (PI / (2 * k) * (-k * T).exp() + 2 * ((-z).exp() * F((z * T - 1) / S) + z.exp() * F(-(z * T + 1) / S)))
N, w = 40000, 0.0
for i in range(N):
    mid, rad = arb(20 * (2 * i + 1)) / (2 * N), 10.0 / N + 1e-15
    e = arb(0, rad); b = c(arb_series([mid, 1], 1))[0] + c(arb_series([arb(mid, rad), 1], 2))[1] * e
    u = float(b.abs_upper()); assert 1 <= u < 1.1; w = max(w, u)
print("cosh(z)(P + Q) on [0, 20] is at most", w, " acceptance at least", 1 / w)
z = arb(20); k = PI * PI / 8 + z * z / 2
print("past 20: cosh(z) Q <= 1 + exp(-40) =", 1 + exp(-40), "; cosh(z) P at 20:", float((z.cosh() * PI / (2 * k) * (-k * T).exp()).mid()))
kappa = 10 * 2.0 ** -32 + 1e-12
def sd(p): return sqrt(1 / 24) if p < 1e-3 else sqrt((2 * tanh(p / 2) - (p / cosh(p / 2) ** 2 if p < 700 else 0)) / (4 * p ** 3))
def span(p):              # the interval of the corollary's proof (every omega' is in it below z = 9.3, all but 5e-14 above), and the mean excess over it
    z = p / 2; k = pi ** 2 / 8 + z * z / 2
    if z < 9.3: return (0.64 + 22.9 / k) / 4, 1.001 * exp(-22.9) / (4 * k)
    m = 77.1 / z; return sqrt(m + m * m / 4) / (2 * z), 0.0
bound = lambda p: kappa * span(p)[0] + span(p)[1]
# below 18.6 the bound and the sd both fall in |psi|, so on a step the ratio is at most the left end's bound over the right end's sd
r = max((bound(i / 100) / sd((i + 1) / 100), i / 100) for i in range(0, 1860))
g = [18.6 * 1.05 ** i for i in range(0, 400)]; q = max((bound(p) / sd(p), p) for p in g)
print("integral of |F' - F| over sd: at psi 0", (kappa * span(0)[0] + span(0)[1]) / sd(0), " integral itself", kappa * span(0)[0] + span(0)[1], " at most, on every step of 0.01 below 18.6 (value, left end):", r, " from 18.6 up (value, |psi|):", q, " at", g[-1], (kappa * span(g[-1])[0]) / sd(g[-1]))
for psi in (0, 0.5, 1, 2.5, 3.1, 5, 12):   # tail's share: p with every refusal kept to its piece, p A_t / (p A_t + (1-p) A_h) as it should be
    z = arb(psi) / 2; P, Q = masses(z); right = float((1 - cdf(T, z)).mid()); print("same piece, |psi|", psi, f"moves the chance of X > t by {float((P / (P + Q)).mid()) - right:.2e}")
