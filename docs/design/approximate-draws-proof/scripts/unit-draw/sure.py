"""Exact size of errors a simulation cannot see: the chance that an outer try is accepted when it should not be.
always: every proposal accepted. redraw: a fresh uniform for the series in place of the one that failed u <= 0.99.
Prints, by |psi|, sup |F - F_wrong| for each. Usage: python3 sure.py > sure.out"""
from exact import *
ctx.prec = 80
def rho(x): x = arb(x); return f0(x) / coef(0, x, bool(x <= T))
def dens(x, z): x = arb(x); return coef(0, x, bool(x <= T)) * (-x * arb(z) ** 2 / 2).exp()
for psi in (0, 1, 2.5, 3.1, 5, 12):
    z = psi / 2; h = 0.0025; xs = [h * (i + 0.5) for i in range(2400)]
    r = [float(rho(x).mid()) for x in xs]; g = [float(dens(x, z).mid()) for x in xs]
    out = []
    for w in ([1.0] * len(r), [0.99 + 0.01 * q for q in r]):
        a = [p * q for p, q in zip(g, r)]; b = [p * q for p, q in zip(g, w)]; A, B = sum(a), sum(b); ca = cb = d = 0
        for p, q in zip(a, b): ca += p / A; cb += q / B; d = max(d, abs(ca - cb))
        out.append(d)
    print(f"|psi| {psi:5.1f}  always {out[0]:.2e}  redraw {out[1]:.2e}")
