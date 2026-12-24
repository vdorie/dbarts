# Corollary 6.5 by an own route: the grid turned into a bound (numerator and sd both fall in psi), the part above 18.6,
# the size of rounding in sds, and the largest move of "a refusal goes back to the same piece" over psi
from mpmath import mp, mpf, tanh, cosh, sinh, sqrt, exp, pi, erfc, npdf, ncdf
mp.dps = 30
kap = 10 * mpf(2) ** -32 + mpf(10) ** -12
var = lambda p: mpf(1) / 24 if p == 0 else (sinh(p) - p) / (4 * p ** 3 * cosh(p / 2) ** 2)
def num(p):
    K = pi ** 2 / 8 + p * p / 8
    return kap * (mpf('0.64') + mpf('22.9') / K) / 4 + mpf('1.001') * exp(mpf('-22.9')) / (4 * K)
b = max((num(mpf(i) / 100) / sqrt(var(mpf(i + 1) / 100)), i / 100) for i in range(1860))
print('below 18.6: largest numerator(left end) / sd(right end)', mp.nstr(b[0], 6), 'cell from', b[1], '; at 0', mp.nstr(num(mpf(0)) / sqrt(var(mpf(0))), 6))
def hi(p):
    z = p / 2; m = mpf('77.1') / z; return kap * sqrt(m + m * m / 4) / (2 * z) / sqrt(var(p))
print('from 18.6 up:', [mp.nstr(hi(mpf(p)), 6) for p in ('18.6', '30', '100', '1e4', '1e50')])
a = sqrt(mpf('77.1')); print('8 E{N^2/77.1; N^2 > 77.1} =', mp.nstr(8 * 2 * (a * npdf(a) + ncdf(-a)) / a ** 2, 4))
x = mpf(4) / mp.log(3); print('a0R/a0L at 3.64:', mp.nstr((pi * x / 2) ** 1.5 * exp(1 / (2 * x) - pi ** 2 * x / 8), 4))
print('1e-11 of the mean, in sds:', [(p, mp.nstr(mpf(10) ** -11 * tanh(mpf(p) / 2) / (2 * mpf(p)) / sqrt(var(mpf(p))), 3)) for p in ('1', '40', '1e4', '1.28e8', '1e12')])
K = lambda z: pi ** 2 / 8 + z * z / 2
Phi = lambda v: erfc(-v / sqrt(2)) / 2
def A(z, x): return 2 * (exp(-z) * Phi((z * x - 1) / sqrt(x)) + exp(z) * Phi(-(z * x + 1) / sqrt(x)))
def move(p):
    z = p / 2; t = mpf(16) / 25; P = pi / (2 * K(z)) * exp(-K(z) * t); Q = A(z, t)
    # right share of the tail: cosh(z) sum (-1)^n int_t^oo e^(-z^2 x/2) a_n^R
    r = cosh(z) * sum((-1) ** n * pi * (n + mpf(1) / 2) * exp(-t * (z * z / 2 + (n + mpf(1) / 2) ** 2 * pi ** 2 / 2)) / (z * z / 2 + (n + mpf(1) / 2) ** 2 * pi ** 2 / 2) for n in range(8))
    return P / (P + Q) - r
g = [(abs(move(mpf(i) / 20)), i / 20) for i in range(0, 400)]
print('same piece: largest move', mp.nstr(max(g)[0], 4), 'at', max(g)[1], '; at 5', mp.nstr(move(mpf(5)), 4), '; at 0', mp.nstr(move(mpf(0)), 4))
