"""Judge sim.c's counts against the exact distribution. Usage: python3 judge.py <output of sim>
Columns: chi-square on 199 degrees of freedom as a normal score (Wilson-Hilferty), the largest gap between the counted
and the exact distribution function at the cell bounds times sqrt(n), z-scores of the mean and variance about the exact
ones, and of the lag-1 correlation."""
import sys
from math import sqrt, tanh, cosh, sinh
from judge_moments import moments
print("  |psi|          n    chi2  score   sqrt(n)D  z(mean)   z(var)   z(lag)")
for line in open(sys.argv[1]):
    w = line.split(); psi, m, n = float(w[0]), int(w[1]), int(w[2]); mean, var, lag = map(float, w[3:6]); c = list(map(int, w[6:]))
    e = n / m; x2 = sum((k - e) ** 2 for k in c) / e; df = m - 1
    score = ((x2 / df) ** (1 / 3) - 1 + 2 / (9 * df)) / sqrt(2 / (9 * df))
    cum = 0; D = 0
    for i, k in enumerate(c): cum += k; D = max(D, abs(cum / n - (i + 1) / m))
    v, mu4 = moments(psi)
    print(f"{psi:7.2f} {n:10d} {x2:7.1f} {score:6.2f} {sqrt(n) * D:9.3f} {mean / sqrt(v / n):8.2f} {(var - v) / sqrt((mu4 - v * v) / n):8.2f} {lag / v * sqrt(n):8.2f}")
