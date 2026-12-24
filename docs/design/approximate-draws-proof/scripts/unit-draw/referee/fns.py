# F2: R's qnorm and the package's log pnorm against mpmath; F3's c0; the uniforms that make the normal infinite
import ctypes, random, math
from mpmath import mp, mpf, erfc, erfinv, sqrt, log, exp, pi, findroot
mp.dps = 60
R = ctypes.CDLL('/usr/lib/R/lib/libR.so'); q = R.Rf_qnorm5; q.restype = ctypes.c_double; q.argtypes = [ctypes.c_double] * 3 + [ctypes.c_int] * 2
P = ctypes.CDLL('./libpn.so').dbarts_pnorm5; P.restype = ctypes.c_double; P.argtypes = [ctypes.c_double] * 3 + [ctypes.c_int] * 2
random.seed(4)
Phi = lambda x: erfc(-x / sqrt(2)) / 2
w = (0, 0); wa = 0
for i in range(20000):
    p = 2.0 ** (-60 * random.random()) if i % 2 else random.random()
    if i % 7 == 0: p = 1 - 2.0 ** (-53 * random.random())
    if i % 11 == 0: p = 0.5 + random.choice((-1, 1)) * 2.0 ** (-50 * random.random() - 1)
    if not 0 < p < 1: continue
    x = q(p, 0, 1, 1, 0)
    if x == 0: continue
    d = (Phi(mpf(x)) - mpf(p)) / (exp(-mpf(x) ** 2 / 2) / sqrt(2 * pi))
    rel = abs(d / x); w = max(w, (float(rel), p))
print('qnorm: largest relative error %.3g = 2^%.1f at p = %r' % (w[0], math.log2(w[0]), w[1]))
w = (0, 0)
for i in range(20000):
    x = random.uniform(-40, 10) if i % 2 else random.uniform(-9, 8)
    if i % 9 == 0: x = -10 ** random.uniform(1, 40)
    v = P(x, 0, 1, 1, 1)
    e = log(Phi(mpf(x))) if x > -1e4 else -mpf(x) ** 2 / 2 - log(-mpf(x) * sqrt(2 * pi)) - 1 / mpf(x) ** 2
    if e == 0 or v == 0: continue
    w = max(w, (float(abs(mpf(v) / e - 1)), x))
print('log pnorm: largest relative error %.3g = 2^%.1f at x = %r' % (w[0], math.log2(w[0]), w[1]))
c0 = 0.5 * 2.328306437080797e-10
print('c0 - 2^-33 = %.3g (above if positive); c0 / 2^27 - 2^-60 = %.3g; quantile there %.4f; 1 - 2^-53: %.4f; 1: %r' % (c0 - 2.0 ** -33, c0 / 2 ** 27 - 2.0 ** -60, q(c0 / 2 ** 27, 0, 1, 1, 0), q(1 - 2.0 ** -53, 0, 1, 1, 0), q(1.0, 0, 1, 1, 0)))
for u2 in (1 - 2.0 ** -27, 1 - 2.0 ** -27 - 2.0 ** -32, 1 - 2.0 ** -32): print('k1 = 2^27 - 1, U2 = 1 - %.3g: argument %r' % (1 - u2, (2.0 ** 27 - 1 + u2) / 2 ** 27))
