"""Judge sim's "sum" output: mean, variance and Laplace transform at 1 of a sum of b draws against PG(b, psi)'s."""
import sys
from math import *
from judge_moments import moments
for line in open(sys.argv[1]):
    psi, b, n, m, v, l, l2 = map(float, line.split()); k2, mu4 = moments(psi)
    V = b * k2; k4 = b * (mu4 - 3 * k2 * k2); M4 = k4 + 3 * V * V
    L = (cosh(psi / 2) / cosh(sqrt(psi * psi / 4 + 0.5))) ** b
    print(f"|psi| {psi:5.1f}  b {b:3.0f}  n {n:.0f}  z(mean) {m / sqrt(V / n):6.2f}  z(var) {(v - V) / sqrt((M4 - V * V) / n):6.2f}  z(Laplace at 1) {(l - L) / sqrt((l2 - l * l) / n):6.2f}")
