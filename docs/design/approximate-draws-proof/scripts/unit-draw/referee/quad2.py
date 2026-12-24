# P and Q again, finer panels (the first run's gap was the quadrature's); and |p - ptilde| at 2^18 cells
from mpmath import mp, mpf, quad, exp, pi, sqrt, ncdf
import sys
mp.dps = 30
t = mpf(16) / 25; w = {}
for zs in ('0', '0.5', '1.25', '1.565', '2.5', '4', '6', '9', '20'):
    z = mpf(zs); K = pi ** 2 / 8 + z * z / 2
    Q = quad(lambda n: 4 / sqrt(2 * pi) * exp(-n * n / 2 - z * z / (2 * n * n)), [mpf(5) / 4 + mpf(i) / 4 for i in range(60)])
    P = quad(lambda x: pi / 2 * exp(-K * x), [t + mpf(i) / K for i in range(0, 72, 3)])
    Pc = pi / (2 * K) * exp(-K * t); Qc = 2 * (exp(-z) * ncdf((t * z - 1) / sqrt(t)) + exp(z) * ncdf(-(t * z + 1) / sqrt(t)))
    w[zs] = (mp.nstr(abs(P / Pc - 1), 2), mp.nstr(abs(Q / Qc - 1), 2))
print('relative gaps of P, Q:', w)
src = open('bounds.py').read()
src = src[:src.index('# outer acceptance')].replace('1 << 15', '1 << 19')
exec(src)
