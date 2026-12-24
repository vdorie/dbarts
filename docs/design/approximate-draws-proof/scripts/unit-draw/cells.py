"""Cell bounds for sim.c: the exact quantiles of PG(1, psi) at 1/200, ..., 199/200. Usage: python3 cells.py > cells.txt"""
from exact import *
ctx.prec = 100
for psi in (0, 1, 2.5, 3.1, 3.2, 5, 12):
    print(psi, 200, *[repr(quantile(arb(i) / 200, abs(psi) / 2) / 4) for i in range(1, 200)])
